classdef BmpcService_HF_AnchorPolicy < handle
    %BMPCSERVICE_HF_ANCHORPOLICY Prepare and execute one anchor/fallback policy.
    % Shared by production HF (with an offline-verified explicit map) and
    % offline seed generation (QP-only lower values). It never evaluates V_L.
    properties (SetAccess = private)
        model
        analyticMap = []
        ellipsoidCache = []
        anchorCache = []
        anchorAltCache = []
    end
    properties (Access = private)
        % Prepared once: 1=analytic/QP, 2=analytic/ellipsoid/QP,
        % 3=ellipsoid/QP, 4=QP only. Avoid per-step function-handle dispatch.
        anchorMode
    end
    methods
        function obj = BmpcService_HF_AnchorPolicy(model, explicitMap)
            if nargin < 2
                explicitMap = [];
            end
            obj.model = model;
            needsAnalytic = false;
            usesEllipsoid = false;
            switch char(model.options.AnchorMethod)
                case 'analytic'
                    needsAnalytic = true;
                    obj.anchorMode = 1;
                case 'ellipsoid'
                    usesEllipsoid = true;
                    if model.options.TryUnconstrainedAnchor
                        needsAnalytic = true;
                        obj.anchorMode = 2;
                    else
                        obj.anchorMode = 3;
                    end
                case 'quadprog'
                    obj.anchorMode = 4;
                otherwise
                    error('BMPC:Options', 'Unknown anchor method.');
            end
            if needsAnalytic
                obj.analyticMap = bmpc_prepare_analytic_anchor(model);
            end
            if usesEllipsoid
                if isempty(explicitMap)
                    error('BMPC:Ellipsoid:MapRequired', ...
                        'Ellipsoid anchors require an offline-verified Explicit map.');
                end
                obj.ellipsoidCache = bmpc_prepare_hf_ellipsoid_geometry(model, explicitMap);
            end
            % Coordinate regularization does not alter the joint-QP objective.
            metric = blkdiag(model.Hred, model.core.lower.H);
            obj.anchorCache = bmpc_prepare_dense_qp(model.HF, model.AF, metric, 'active-set');
            obj.anchorAltCache = bmpc_prepare_dense_qp(model.HF, model.AF, metric, ...
                'interior-point-convex');
        end

        function a = acquireAnchor(obj, x, p2, cap, capTol)
            % Ordered candidate cascade, prepared once in the constructor:
            % analytic -> (optional ellipsoid) -> original constrained joint QP.
            % Preserve the analytic cap/KKT check before trying ellipsoid. The
            % ellipsoid is feasibility-only and never replaces the QP fallback.
            x = x(:);
            mode = obj.anchorMode;
            d = obj.model;
            used = false;

            %% A. Optional unconstrained analytic candidate
            if mode == 1 || mode == 2
                [a, used] = bmpc_hf_analytic_anchor(d, x, obj.analyticMap, mode == 2);
                if used && mode == 2
                    % Ellipsoid mode has a stronger cap/KKT precheck than the
                    % analytic-only policy. It uses the original tolerances.
                    o = d.options;
                    used = isfinite(cap) && isfinite(capTol) && capTol >= 0 && ...
                        a.value <= cap + capTol && ...
                        a.kkt.primal <= o.LinearTolerance && ...
                        a.kkt.stationarity <= o.KKTTolerance;
                end
            end

            %% B. Native ellipsoid candidate only when analytic was not certified
            if ~used && (mode == 2 || mode == 3)
                [a, used] = bmpc_hf_ellipsoid_anchor_candidate( ...
                    d, obj.ellipsoidCache, x, p2, cap, capTol);
            end

            %% C. Original joint-QP fallback and common evidence contract
            if ~used
                a = joint_qp_anchor(obj, x);
            end
            a = bmpc_anchor_candidate(a);
        end
    end
end

% The analytic and original-joint-QP algorithms are shared between seed
% generation and production. Only the thin dispatch wrappers were inlined.

% Solve the original constrained joint QP when no cheaper anchor is certified.
function a = joint_qp_anchor(obj, x)
    d = obj.model;
    o = d.options;

    %% Fully constrained joint-QP fallback
    % The Lyapunov-feasible anchor is a joint convex QP:
    % min_{xi,W} (1/2)*z'*HF*z+(fF*x)'*z, AF*z<=bF-EF*x.
    % No quadratic constraint is introduced: compare the optimum's
    % separately checked witness value to the Lyapunov cap afterward.
    f = d.fF * x;
    b = d.bF - d.EF * x;
    qp = [];
    errorReason = '';
    attempts = 0;
    for k = 1:2
        attempts = attempts + 1;
        if k == 1
            c = obj.anchorCache;
        else
            c = obj.anchorAltCache;
        end
        try
            candidate = bmpc_dense_qp(c, f, b, o);
            if candidate.accepted
                qp = candidate;
                errorReason = '';
                break;
            end
            errorReason = sprintf('KKT_or_exitflag_%g', candidate.exitflag);
            qp = candidate;
        catch err
            errorReason = err.identifier;
        end
    end
    if isempty(qp)
        z = nan(d.r + d.q, 1);
        mu = nan(size(b));
        status = -1;
        iterations = NaN;
    else
        z = qp.z;
        mu = qp.mu;
        status = qp.exitflag;
        iterations = NaN;
        if isfield(qp.output, 'iterations')
            iterations = qp.output.iterations;
        end
    end
    xi = z(1:d.r);
    W = z(d.r + 1:end);
    U = d.DL * x + d.T * xi;
    y = d.core.plant.A * x + d.core.plant.B * d.core.plant.E0 * U;
    slack = b - d.AF * z;
    grad = d.HF * z + f + d.AF' * mu;
    kkt = struct('primal', max([0; -slack]), 'dual', max([0; -mu]), ...
        'stationarity', norm(grad, inf) / max([1, norm(d.HF * z, inf), norm(f, inf), norm(d.AF' * mu, inf)]), ...
        'complementarity', norm(mu .* slack, inf) / max(1, norm(mu, inf) * norm(slack, inf)));
    if all(isfinite([W; y]))
        [J, Y] = bmpc_hf_witness_cost(d, W, y);
    else
        J = NaN;
        Y = nan(d.core.dimensions.n, d.core.dimensions.N + 1);
    end
    % Solver status is necessary but not sufficient: recheck primal,
    % dual, stationarity and complementarity residuals, and original
    % physical inequalities independently of quadprog acceptance.
    raw = max([0; [d.core.lower.A; d.core.upper.A] * U+(-[d.core.lower.Bx; d.core.upper.Bx]) * x-[d.core.lower.b0; d.core.upper.b0]; ...
    d.GW * W+d.EW * y-d.hW]);
    valid = ~isempty(qp) && qp.accepted && all(isfinite([z; mu; U; y; J; Y(:)])) && ...
        raw <= o.LinearTolerance && kkt.primal <= o.LinearTolerance && ...
        kkt.dual <= o.KKTTolerance && kkt.stationarity <= o.KKTTolerance && ...
        kkt.complementarity <= o.KKTTolerance;
    a = struct('z', z, 'xi', xi, 'U', U, 'W', W, 'y', y, 'Y', Y, ...
        'mu', mu, 'value', J, 'status', status, 'iterations', iterations, ...
        'optimal', valid, ...
        'kkt', kkt, 'dynamicsResidual', 0, ...
        'source', 'quadprog_anchor', ...
        'quadprogCalled', true, 'quadprogAccepted', valid, ...
        'quadprogAttempts', attempts, ...
        'quadprogFailure', errorReason);
end

function c = bmpc_prepare_analytic_anchor(d)
    %BMPC_PREPARE_ANALYTIC_ANCHOR Affine minimizer of the joint anchor QP.
    % J(W;y)=J0(y)+0.5*(W-DL*y)'*H*(W-DL*y), J0=0.5*y'*P0*y.
    % The analytic point is accepted only if original inequalities are satisfied.
    core = d.core;
    P0 = core.lowerValue.modifiedLowerY + core.lower.Cx' * d.DL;
    P0 = (P0 + P0') / 2;
    c = struct('ready', false, 'Kz', []);
    [R, p] = chol(P0);
    if p ~= 0
        return;
    end
    [L, S, V] = svd(R * d.F, 'econ');
    sigma = diag(S);
    if isempty(sigma) || sigma(1) == 0
        idx = [];
        Kxi = zeros(d.r, core.dimensions.n);
    else
        % Resolve the unconstrained minimizer using rank-revealing least squares.
        cut = 100 * max(size(R * d.F)) * eps(sigma(1));
        idx = find(sigma > cut);
        Kxi = -V(:, idx) * bsxfun(@rdivide, L(:, idx)' * R * d.Ax, sigma(idx));
    end
    Ky = d.Ax + d.F * Kxi;
    KW = d.DL * Ky;
    Kz = [Kxi; KW];
    res = d.HF * Kz + d.fF;
    den = max([norm(d.HF * Kz, inf), norm(d.fF, inf), realmin]);
    if ~all(isfinite(Kz(:))) || norm(res, inf) / den > 1e-10
        return;
    end
    c.Kz = Kz;
    c.ready = true;
end

function [a, used] = bmpc_hf_analytic_anchor(d, x, c, ignoreNormLimit)
    %BMPC_ANALYTIC_ANCHOR Test the unconstrained anchor near equilibrium.
    % The state threshold determines when to attempt it; original constraints
    % and the Lyapunov value cap determine whether it can be accepted.
    a = [];
    used = false;
    x = x(:);
    if ~d.options.AnalyticAnchor || ~c.ready || ~all(isfinite(x)) || ...
            (~ignoreNormLimit && norm(x, inf) > d.options.AnalyticAnchorMaxNorm), return;
    end
    z = c.Kz * x;
    xi = z(1:d.r);
    W = z(d.r + 1:end);
    U = d.DL * x + d.T * xi;
    y = d.core.plant.A * x + d.core.plant.B * d.core.plant.E0 * U;
    b = d.bF - d.EF * x;
    f = d.fF * x;
    slack = b - d.AF * z;
    % Test the original physical rows at the computed candidate.
    raw = [[d.core.lower.A; d.core.upper.A] * U+(-[d.core.lower.Bx; d.core.upper.Bx]) * x-[d.core.lower.b0; d.core.upper.b0]; d.GW * W+d.EW * y-d.hW];
    if ~all(isfinite([z; U; y; raw; slack])) || any(slack < 0) || any(raw > 0)
        return;
    end
    grad = d.HF * z + f;
    relative = norm(grad, inf) / max([norm(d.HF * z, inf), norm(f, inf), realmin]);
    if relative > 1e-9
        return;
    end
    [J, Y] = bmpc_hf_witness_cost(d, W, y);
    if ~isfinite(J) || J < 0
        return;
    end
    kkt = struct('primal', max([0; -slack; raw]), 'dual', 0, ...
        'stationarity', norm(grad, inf) / max([1, norm(d.HF * z, inf), norm(f, inf)]), ...
        'complementarity', 0, 'stationarityRelative', relative);
    a = struct('z', z, 'xi', xi, 'U', U, 'W', W, 'y', y, 'Y', Y, ...
        'mu', zeros(size(b)), 'value', J, 'status', NaN, 'iterations', NaN, ...
        'optimal', true, 'kkt', kkt, 'dynamicsResidual', 0, ...
        'source', 'analytic_unconstrained');
    used = true;
end
