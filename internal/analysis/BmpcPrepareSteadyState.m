function steady = BmpcPrepareSteadyState(cfg)
    %BMPcPREPARESTEADYSTATE Compute the steady-state basis and economic target.
    %   S=[I-A,-B], im Z=ker S, [x_inf;u_inf]=[Zx;Zu]*theta_inf.
    %   Minimize the upper stage cost subject to both layers' steady constraints.
    %   An optional stability target may differ from the economic equilibrium.

    %% A. Steady manifold: S = [I - A, -B], im(Z) = ker(S).
    % A and B are physical plant matrices; Z = [Zx;Zu] is an m-column basis.
    A = double(cfg.model.A);
    B = double(cfg.model.B);
    n = size(A, 1);
    m = size(B, 2);
    S = [eye(n)-A, -B];
    assert(rank(S) == n, ...
        'BMPC:SteadyRank', 'Require a full-row-rank steady-state equation.');
    if isfield(cfg, 'steadyState') && isfield(cfg.steadyState, 'basis') && ...
            ~isempty(cfg.steadyState.basis)
        Z = double(cfg.steadyState.basis);
        kind = 'user';
    else
        Z = null(S);
        kind = 'null';
    end
    assert(rank(Z) == m && ...
        norm(S * Z, 'fro') <= 1e-9 * max(1, norm(S, 'fro') * norm(Z, 'fro')), ...
        'BMPC:SteadyBasis', 'Basis must span ker[I-A,-B].');
    Zx = Z(1:n, :);
    Zu = Z(n + 1:end, :);

    %% B. Economic steady-state QP in theta coordinates.
    % J_s(theta) = 0.5*theta'*H*theta + f'*theta + constant.
    cost = cfg.upper.cost;
    Q = double(cost.Q);
    R = double(cost.R);
    linear = bmpc_stage_linear_cost(cost, n, m);
    xt = zeros(n, 1);
    ut = zeros(m, 1);
    if isfield(cost, 'referenceState') && ~isempty(cost.referenceState)
        xt = double(cost.referenceState(:));
    end
    if isfield(cost, 'referenceInput') && ~isempty(cost.referenceInput)
        ut = double(cost.referenceInput(:));
    end
    H = Zx' * Q * Zx + Zu' * R * Zu;
    H = (H + H') / 2;
    f = Zx' * (linear.x + linear.xNext - Q * xt) + ...
        Zu' * (linear.u - R * ut);
    assert(min(eig(H)) > 1e-12 * max(1, norm(H, 2)), ...
        'BMPC:SteadyCost', 'Steady stage cost must be strictly convex on ker(S).');

    %% C. Steady-state constraints: G*theta <= h.
    % Evaluate both lower/upper physical rows at x = Zx*theta, u = Zu*theta.
    G = zeros(0, m);
    h = zeros(0, 1);
    for key = {'lower', 'upper'}
        layer = cfg.(key{1});
        if ~isfield(layer, 'constraints')
            continue;
        end
        c = layer.constraints;
        if isfield(c, 'bounds')
            bd = c.bounds;
            if isfield(bd, 'uMax') && ~isempty(bd.uMax)
                [G, h] = append_time_bounds(G, h, Zu, bd.uMax);
            end
            if isfield(bd, 'uMin') && ~isempty(bd.uMin)
                [G, h] = append_time_bounds(G, h, -Zu, -bd.uMin);
            end
            if isfield(bd, 'xMax') && ~isempty(bd.xMax)
                [G, h] = append_time_bounds(G, h, Zx, bd.xMax);
            end
            if isfield(bd, 'xMin') && ~isempty(bd.xMin)
                [G, h] = append_time_bounds(G, h, -Zx, -bd.xMin);
            end
        end
        if isfield(c, 'stage') && ~isempty(c.stage)
            % At an equilibrium, both pre/next states equal x_inf and u_k=u_inf.
            for stageIndex = 1:numel(c.stage)
                st = c.stage(stageIndex);
                if isfield(st, 'steps') && isempty(st.steps)
                    continue;
                end
                Cx = zeros(0, n);
                Cu = zeros(0, m);
                if isfield(st, 'Cx') && ~isempty(st.Cx)
                    Cx = double(st.Cx);
                end
                if isfield(st, 'Cu') && ~isempty(st.Cu)
                    Cu = double(st.Cu);
                end
                rows = max(size(Cx, 1), size(Cu, 1));
                if isempty(Cx)
                    Cx = zeros(rows, n);
                end
                if isempty(Cu)
                    Cu = zeros(rows, m);
                end
                rhs = zeros(rows, 1);
                if isfield(st, 'c') && ~isempty(st.c)
                    rhs = st.c;
                end
                if rows > 0
                    [G, h] = append(G, h, Cx * Zx + Cu * Zu, rhs);
                end
            end
        end
        if isfield(c, 'terminal') && ~isempty(c.terminal)
            term = c.terminal;
            Aterm = zeros(0, n);
            Cu = zeros(0, m);
            if isfield(term, 'A') && ~isempty(term.A)
                Aterm = double(term.A);
            end
            if isfield(term, 'Cu') && ~isempty(term.Cu)
                Cu = double(term.Cu);
            end
            rows = max(size(Aterm, 1), size(Cu, 1));
            if isempty(Aterm)
                Aterm = zeros(rows, n);
            end
            if isempty(Cu)
                Cu = zeros(rows, m);
            end
            rhs = zeros(rows, 1);
            if isfield(term, 'b') && ~isempty(term.b)
                rhs = term.b;
            end
            if rows > 0
                [G, h] = append(G, h, Aterm * Zx + Cu * Zu, rhs);
            end
        end
        if isfield(c, 'terminalSeed')
            seed = c.terminalSeed;
            [G, h] = append(G, h, double(seed.A) * Zx, seed.b);
        end
        if isfield(c, 'condensed') && ~isempty(c.condensed)
            % At steady state, each horizon stage satisfies x=Zx*theta, u=Zu*theta.
            spec = c.condensed;
            N = cfg.N;
            AU = zeros(0, N * m);
            if isfield(spec, 'AU') && ~isempty(spec.AU)
                AU = double(spec.AU);
            end
            rows = size(AU, 1);
            b0 = zeros(rows, 1);
            Bx = zeros(rows, n);
            if isfield(spec, 'b0') && ~isempty(spec.b0)
                b0 = double(spec.b0(:));
            end
            if isfield(spec, 'Bx') && ~isempty(spec.Bx)
                Bx = double(spec.Bx);
            end
            if rows > 0
                [G, h] = append(G, h, AU * kron(ones(N, 1), Zu) - Bx * Zx, b0);
            end
        end
    end

    %% D. Prepared steady-state QP and original-coordinate KKT validation.
    % External numerical backend: factorize once, then solve the convex QP.
    qp = bmpc_prepare_dense_qp(H, G, H, 'interior-point-convex');
    a = bmpc_dense_qp(qp, f, h);
    if ~a.accepted
        error('BMPC:SteadySolve', 'Steady-stage QP was not certified.');
    end
    theta = a.z;
    lambda = a.mu;
    qpFlag = NaN;
    solveKind = 'unconstrained-stationary';
    if a.numericCall
        qpFlag = a.exitflag;
        solveKind = 'constrained-quadprog';
    end
    assert(all(G * theta <= h + 1e-8 * max(1, norm(h, inf))), ...
        'BMPC:SteadySolve', 'Steady optimum violates admissibility.');
    % Verify primal/dual feasibility, stationarity, and complementarity in theta.
    stationarity = H * theta + f + G' * lambda;
    slack = G * theta - h;
    primal = max([0; slack]);
    dual = max([0; -lambda]);
    complementarity = norm(lambda .* slack, inf);
    stationarityResidual = norm(stationarity, inf);
    scaleS = max(1, norm(H * theta, inf) + norm(f, inf) + norm(G' * lambda, inf));
    scaled = [primal / max(1, norm(h, inf)), dual / max(1, norm(lambda, inf)), stationarityResidual / scaleS, ...
    complementarity / max(1, norm(lambda, inf) * max(1, norm(h, inf)))];
    status = 'conditional';
    if all(isfinite(scaled)) && max(scaled) <= 1e-7
        status = 'verified';
    end
    kkt = struct('Status', status, 'Coordinates', 'theta: [x;u]=Z*theta', 'SolveKind', solveKind, 'ExitFlag', qpFlag, ...
        'PrimalResidual', primal, 'DualResidual', dual, 'StationarityResidual', stationarityResidual, ...
        'ComplementarityResidual', complementarity, 'ScaledResiduals', scaled, 'Tolerance', 1e-7);
    x = Zx * theta;
    u = Zu * theta;
    steady = struct('Zx', Zx, 'Zu', Zu, 'theta', theta, 'x', x, 'u', u, ...
        'basisSource', kind, 'stageValue', 0.5 * (x - xt)' * Q * (x - xt) + ...
        0.5 * (u - ut)' * R * (u - ut) + ...
        (linear.x + linear.xNext)' * x + linear.u' * u, ...
        'stageLinear', linear, 'kkt', kkt);
end

function [G, h] = append(G, h, A, b)
    b = double(b(:));
    % A +Inf RHS denotes a missing upper bound; a -Inf RHS is infeasible.
    keep = isfinite(b);
    G = [G; A(keep, :)];
    h = [h; b(keep)];
end

function [G, h] = append_time_bounds(G, h, Z, b)
    % Evaluate time-varying horizon bounds at the constant steady pair.
    b = double(b(:));
    [G, h] = append(G, h, repmat(Z, numel(b) / size(Z, 1), 1), b);
end
