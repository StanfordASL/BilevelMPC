function r = bmpc_exact_step(d, lowerSolver, x)
    %BMPC_EXACT_STEP Solve the exact successor-value QCQP for P2h/P2hM.
    % Optimize the upper reference jointly with a lower-value witness W:
    % G_L(W;x+)<=0, J_L(W;x+)<=alpha*V_L(x).
    % Apply the recovered reference through the original lower MPC.

    %% A. Physical problem and analytic equilibrium acceptance.
    % Deviation state e=x-x_inf; candidate U must satisfy both physical layers.
    clock = tic;
    core = d.core;
    o = d.options;
    x = x(:);
    nr = d.r;
    q = d.q;
    a = d.exact;
    assert(numel(x) == core.dimensions.n && all(isfinite(x)), 'BMPC:WitnessState', 'Invalid state.');
    r = exact_empty_record(d.qcqpOptions);
    % At equilibrium, zero deviation satisfies the successor constraints.
    upperGradientTolerance = 100 * eps(max(1, norm(core.upper.H, inf) + norm(core.upper.Cx, inf)));
    if all(x == 0) && norm(core.upper.f0, inf) <= upperGradientTolerance
        U = zeros(q, 1); r.accepted = max([0; [core.lower.A; core.upper.A] * U-[core.lower.b0; core.upper.b0]; ...
            core.lower.A * U-core.lower.b0]) <= 0;
        r.status = 'exact_equilibrium';
        r.U = U;
        r.Uactual = U;
        r.W = U;
        r.TH = U;
        r.f = 0;
        r.u = zeros(core.dimensions.m, 1);
        r.xnext = zeros(core.dimensions.n, 1);
        r.value = struct('accepted', true, 'upper', 0, 'lower', 0, 'reused', false, 'source', 'analytic_equilibrium');
        r.valueCap = 0;
        r.appliedWitnessCost = 0;
        r.appliedWitnessResidual = 0;
        r.cascadeError = 0;
        r.referenceSpanError = 0;
        r.linearViolation = 0;
        r.stageCost = 0;
        r.optimal = r.accepted;
        r.timing.Total_ms = 1000 * toc(clock);
        return;
    end

    %% B. Current lower value and decrease cap alpha*V_L(e).
    % External lower-value service supplies a conservative certified cap.
    % Compute V_L(x) and its certified decrease cap.
    [r, cap, capTol] = exact_current_value_phase(r, d, lowerSolver, x);
    if ~r.value.accepted
        r.timing.Total_ms = 1000 * toc(clock);
        return;
    end

    %% C. Joint upper/witness QCQP in scaled coordinates.
    % Form the QCQP in numerically scaled coordinates.
    [r, qp, modelReady] = exact_joint_model_phase(r, d, x, cap);
    if ~modelReady
        r.timing.Total_ms = 1000 * toc(clock);
        return;
    end

    %% D. External SQP/QCQP solve and original KKT checks.
    % Solve the convex QCQP and verify its KKT conditions.
    [r, sol, sqp, solved] = exact_sqp_phase(r, d, qp);
    if ~solved
        r = exact_retain_rejection(r, sqp, a.options, x, cap, qp);
        r.timing.Total_ms = 1000 * toc(clock);
        return;
    end

    %% E. Recover the reference and the physical lower tracking input.
    % Reconstruct Theta and apply the constrained lower MPC.
    [r, U, W, TH] = exact_tracking_phase(r, d, x, cap, qp, sol);
    if ~r.tracking.accepted
        r = exact_retain_rejection(r, sqp, a.options, x, cap, qp);
        r.timing.Total_ms = 1000 * toc(clock);
        return;
    end

    %% F. Physical postcheck and applied-input certification.
    % Check witness value, physical constraints, and applied upper cost.
    r = exact_applied_certificate_phase(r, d, x, U, W, TH, cap, capTol, sqp);
    if ~r.accepted
        r = exact_retain_rejection(r, sqp, a.options, x, cap, qp);
    end
    r.timing.Total_ms = 1000 * toc(clock);
end

function [r, cap, capTol] = exact_current_value_phase(r, d, lowerSolver, x)
    % Bound V_L(x) from below to obtain a conservative Lyapunov cap.
    o = d.options;
    cap = NaN;
    capTol = NaN;
    r.value = lowerSolver.evaluateLowerValue(x);
    r.value.reused = false;
    if ~r.value.accepted
        r.status = 'current_lower_PL_failed';
        return;
    end
    cap = d.alpha * r.value.lower;
    capTol = o.CapAbsoluteTolerance + o.CapRelativeTolerance * r.value.upper;
    r.valueCap = cap;
end

function [r, qp, ready] = exact_joint_model_phase(r, d, x, cap)
    % A zero Lyapunov cap reduces to an affine equality C*z+c=0.
    o = d.options;
    a = d.exact;
    nr = d.r;
    q = d.q;
    qp = [];
    ready = false;
    % xi=scale*Jr*w; W = Dw*y+scale*Kw*v.  Retain every original
    % successor lower inequality and the constrained-value witness.  The upper
    % quadratic is 1/2||w||^2+pn'*w (up to a constant independent of w).
    % The SINGLE direct QCQP/SQP backend also handles local h, without an SOC
    % epigraph or coneprog.  Scaling is tied to x, not an absolute cap cutoff.

    %% A. Normalize the exact quadratic value constraint without relaxing it.
    scale = max(norm(x, inf), 1e-100);
    if all(x == 0)
        scale = 1;
    end
    % The exact-QCQP objective uses the prepared affine gradient; no
    % per-state public-view function handle is needed inside the solver.
    affine = d.view.affine;
    p = affine.Fx * x + affine.f0;
    pn = (a.Rr' \ p) / scale;
    offset = a.Lx * (x / scale);
    radiusSquared = 2 * cap / scale ^ 2;
    assert(isfinite(radiusSquared) && radiusSquared >= 0, 'BMPC:WitnessCap', 'Invalid decrease cap.');
    zeroBasis = [];
    zeroParticular = [];
    zeroRank = NaN;
    zeroCenter = [];

    %% B. Zero cap: exact affine nullspace; positive cap: joint QCQP.
    if cap == 0
        % A zero norm-squared witness forces v=0 and Sy*(F*Jr*w+Ax*x/scale)=0.
        % Solve the exact affine set first. This retains ALL free future-input
        % directions (especially MIMO full h) and never relaxes zero into a
        % small positive radius. Redundant equalities are removed by SVD.
        Gzero = a.LzC(1:end - q, 1:nr);
        czero = offset(1:end - q);
        [Uz, Sz, Vz] = svd(Gzero);
        nSingular = min(size(Gzero));
        singular = diag(Sz(1:nSingular, 1:nSingular));
        zeroRank = sum(singular > max(size(a.LzC)) * eps(max([1; singular])));
        Uz = Uz(:, 1:zeroRank);
        consistency = norm(czero - Uz * (Uz' * czero), inf);
        r.qcqp.zeroCapRank = q + zeroRank;
        r.qcqp.zeroCapNullity = nr - zeroRank;
        r.qcqp.zeroCapConsistencyResidual = consistency;
        if consistency > 1e-10 * max(1, norm(czero, inf))
            r.status = 'QCQP_zero_cap_infeasible';
            return;
        end
        zeroParticular = zeros(nr, 1);
        if zeroRank > 0
            zeroParticular = -Vz(:, 1:zeroRank) * ((Uz' * czero) ./ singular(1:zeroRank));
        end
        zeroBasis = Vz(:, zeroRank + 1:end);
        dimension = size(zeroBasis, 2);
        H = zeroBasis' * zeroBasis;
        qobj = zeroBasis' * (zeroParticular + pn);
        linearA = scale * a.A(:, 1:nr) * zeroBasis;
        linearB = a.b - a.E * x - scale * a.A(:, 1:nr) * zeroParticular;
        C = zeros(0, dimension);
        c = zeros(0, 1);
        radiusSquared = 0;
        x0 = -qobj; % unconstrained optimum in orthonormal nullspace
        r.qcqp.upperCoordinates = 'zero-cap-nullspace-sqp';
    else
        % Direct semidefinite joint QCQP in (w,v). The objective has zero
        % Hessian in the witness directions; this is deliberate, not regularized.
        dimension = nr + q;
        H = blkdiag(eye(nr), zeros(q));
        qobj = [pn; zeros(q, 1)];
        linearA = scale * a.A;
        linearB = a.b - a.E * x;
        % Normalize the convex quadratic inequality without changing its cap.
        normScale = max([1, norm(a.LzC, 'fro'), norm(offset), sqrt(radiusSquared)]);
        C = a.LzC / normScale;
        c = offset / normScale;
        radiusSquared = radiusSquared / (normScale ^ 2);
        x0 = [-pn; zeros(q, 1)];
        r.qcqp.upperCoordinates = 'direct-joint-sqp';
    end
    % Retain the same exact joint QCQP and one SQP backend. Even at ordinary
    % state magnitudes, the successor map F*Jr can have a large nullspace:
    % its economic directions are unconstrained by Lyapunov decrease but not
    % by the physical input rows. Center/scale these directions only when
    % the zero point is independently feasible in the supplied joint model.
    % At any other state use the original direct-joint coordinates. This is
    % a NUMERICAL conditioning check, not a Method/terminal-policy switch.

    %% C. Optional numerical range/null coordinates; physical model unchanged.
    rangeNull = [];
    objectiveScale = max(1, norm(qobj, inf));
    if cap > 0
        rangeNull = bmpc_exact_range_null_model(d, a, x, scale, cap, p);
        if ~isempty(rangeNull)
            H = rangeNull.H;
            qobj = rangeNull.q;
            linearA = rangeNull.A;
            linearB = rangeNull.b;
            C = rangeNull.C;
            c = rangeNull.c;
            radiusSquared = rangeNull.radiusSquared;
            x0 = zeros(dimension, 1);
            objectiveScale = rangeNull.objectiveScale;
            r.qcqp.upperCoordinates = 'direct-joint-range-null-sqp';
            r.qcqp.rangeNull = rangeNull.evidence;
        end
    end
    % Divide the entire original-coordinate-equivalent objective by a
    % strictly positive number. No constraint or original physical cost is
    % weakened, and no SQP exit flag is promoted into acceptance.
    assert(isfinite(objectiveScale) && objectiveScale > 0, ...
        'BMPC:WitnessObjectiveScale', 'Nonfinite exact-QCQP objective scaling.');
    H = H / objectiveScale;
    qobj = qobj / objectiveScale;
    if objectiveScale > 1
        % The unconstrained minimizer -pn can be O(1/||x||) outside the
        % feasible cone. This normalized start is O(1), without changing
        % the optimization variables or dropping any original inequalities.
        x0 = x0 / objectiveScale;
    end

    %% D. Normalize inequalities and return the original-equivalent QCQP.
    rowScale = max([ones(size(linearB)), sqrt(sum(linearA .^ 2, 2)), abs(linearB)], [], 2);
    linearA = linearA ./ rowScale;
    linearB = linearB ./ rowScale;
    model = struct('H', H, 'q', qobj, 'A', linearA, 'b', linearB, ...
        'Aeq', zeros(0, dimension), 'beq', zeros(0, 1), ...
        'C', C, 'c', c, 'radiusSquared', radiusSquared, 'x0', x0);
    qp = struct('model', model, 'scale', scale, 'objectiveScale', objectiveScale, ...
        'dimension', dimension, 'rangeNull', rangeNull, 'rowScale', rowScale, ...
        'zeroParticular', zeroParticular, 'zeroBasis', zeroBasis);
    ready = true;
end

% File-local conditioning subproblem used only by exact_joint_model_phase.
function model = bmpc_exact_range_null_model(d, a, x, scale, cap, p)
    %BMPC_EXACT_RANGE_NULL_MODEL Stable coordinates for the SAME
    % successor-value joint QCQP when the range/null center is feasible.
    %
    %   xi=Jr*(center+map*zUpper),  W=Dw*y+scale*Kw*v,
    %   y=Ax*x+F*xi.
    % The upper coordinates are split by the physical successor map F*Jr:
    %   center=-Qnull*(Qnull'*Jr'*p),
    %   map=[scale*Qrange, sqrt(scale*sigma)*Qnull].
    % This keeps the successor-changing directions O(1), centers the freely
    % economic directions at their unconstrained upper optimum, and scales
    % their deviations by sqrt(scale*sigma). Every constraint remains the
    % original joint QCQP after an invertible affine change of coordinates.
    % sigma/scale is the strictly positive objective divisor; the witness
    % directions retain zero upper curvature and are NEVER regularized.
    model = [];
    nr = d.r;
    q = d.q;
    physicalMap = d.F * a.Jr;
    [~, S, V] = svd(physicalMap);
    % Full SVD returns a rectangular S when the successor map is wide.
    % MATLAB diag(S) treats a 1-by-r SISO row as a vector and constructs
    % an r-by-r matrix. Extract the square diagonal block first, retaining
    % the FULL V basis (including all physical null directions).
    nSingular = min(size(physicalMap));
    singular = diag(S(1:nSingular, 1:nSingular));
    rankTolerance = max(size(physicalMap)) * eps(max([1; singular]));
    k = sum(singular > rankTolerance);
    if k < 1 || k >= nr
        return;
    end
    Qrange = V(:, 1:k);
    Qnull = V(:, k + 1:end);
    residual = norm(physicalMap * Qnull, inf);
    allowed = 256 * eps(max(1, norm(physicalMap, inf))) * max(size(physicalMap));
    if ~isfinite(residual) || residual > allowed
        return;
    end
    pr = a.Jr' * p(:);
    rangeGradient = norm(Qrange' * pr, inf);
    sigma = max(1, rangeGradient);
    % When both the state and the PHYSICAL upper gradient approach zero,
    % the pure-quadratic upper objective has p=O(scale).  Using sigma=1
    % would divide its range curvature/gradient by 1/scale and amplify its
    % null-direction scale from O(scale) to O(sqrt(scale)).  Native SQP
    % stationarity would then be too weak to certify O(scale) input accuracy.
    % Keep the established economic-affine normalization otherwise.  This
    % is a numerical size test, never a Method or certificate selector.
    if scale < sqrt(eps(1)) && norm(pr, inf) < sqrt(eps(1))
        sigma = max(scale, rangeGradient);
    end
    objectiveScale = sigma / scale;
    nullScale = sqrt(scale * sigma);
    % The public SQP evidence requires a divisor >= 1. Keep the original
    % direct coordinates instead of inflating this well-scaled objective.
    if ~isfinite(objectiveScale) || objectiveScale < 1 || ~isfinite(nullScale) || nullScale <= 0
        return;
    end
    center = -Qnull * (Qnull' * pr);
    map = [scale * Qrange, nullScale * Qnull];
    % Objective = constant + scale*sigma * [
    %    0.5*(scale/sigma)*||zRange||^2
    %  + (Qrange'*pr/sigma)'*zRange + 0.5*||zNull||^2 ].
    % Store its pre-divisor coefficients; the caller's ONE normalization
    % operation produces exactly this physical-equivalent quadratic.
    H = blkdiag(eye(k), (sigma / scale) * eye(nr - k), zeros(q));
    qobj = [(Qrange' * pr) / scale; zeros(nr-k+q, 1)];
    A = [a.A(:, 1:nr) * map, scale * a.A(:, nr+(1:q))];
    b = a.b - a.E * x(:) - a.A(:, 1:nr) * center;
    % Keep the small floating-point null-map residual rather than silently
    % dropping a constraint term. The original physical postcheck remains.
    C = [a.LzC(:, 1:nr) * (map / scale), a.LzC(:, nr+(1:q))];
    c = a.Lx * (x(:) / scale) + a.LzC(:, 1:nr) * (center / scale);
    r2 = 2 * cap / scale ^ 2;
    normal = max([1, norm(C, 'fro'), norm(c), sqrt(r2)]);
    C = C / normal;
    c = c / normal;
    r2 = r2 / (normal ^ 2);
    arrays = [H(:); qobj; A(:); b; C(:); c; r2];
    if any(~isfinite(arrays)) || r2 <= 0
        return;
    end
    % The nominally upper-optimal null point is preferred as an initial
    % point only when independently feasible in the ACTUAL supplied model.
    % A near-boundary/infeasible center falls back to the original model.
    if max([0; -b; c' * c-r2]) > 1e-12
        return;
    end
    evidence = struct('RangeRank', k, 'Nullity', nr - k, ...
        'PhysicalNullResidual', residual, 'PhysicalNullAllowance', allowed, ...
        'NullScale', nullScale, 'ObjectiveDivider', objectiveScale, ...
        'StartPrimalViolation', max([0; -b; c' * c-r2]));
    model = struct('H', H, 'q', qobj, 'A', A, 'b', b, ...
        'C', C, 'c', c, 'radiusSquared', r2, 'center', center, 'map', map, ...
        'objectiveScale', objectiveScale, 'evidence', evidence);
end

function [r, sol, sqp, solved] = exact_sqp_phase(r, d, qp)
    % Solve the joint QCQP with fmincon SQP and record its certificate.
    a = d.exact;
    model = qp.model;
    dimension = qp.dimension;
    scale = qp.scale;
    objectiveScale = qp.objectiveScale;
    nr = d.r;
    q = d.q;
    rowScale = qp.rowScale;
    [sol, sqp] = bmpc_direct_qcqp_sqp(model, a.options);
    r.qcqp.called = sqp.called;
    r.qcqp.exitflag = sqp.exitflag;
    r.qcqp.singleton = sqp.singleton;
    r.qcqp.singletonCertificate = sqp.singletonCertificate;
    r.qcqp.output = sqp.output;
    r.qcqp.lambda = sqp.lambda;
    r.qcqp.attempts = sqp.attempts;
    r.qcqp.kkt = sqp.kkt;
    r.qcqp.sqpStatus = sqp.status;
    r.qcqp.sqpCertified = sqp.accepted;
    r.qcqp.stateScale = scale;
    r.qcqp.objectiveScale = objectiveScale;
    r.qcqp.originalDecisionDimension = nr + q;
    r.qcqp.upperDecisionDimension = dimension;
    r.qcqp.upperCoordinateLower = -inf(dimension, 1);
    r.qcqp.upperCoordinateUpper = inf(dimension, 1);
    r.qcqp.suppliedModel = sqp.model;
    r.qcqp.linearRowScale = rowScale;
    solved = sqp.accepted && numel(sol) == dimension && all(isfinite(sol));
    if ~solved
        r.status = 'QCQP_solver_failed';
    end
end

function [r, U, W, TH] = exact_tracking_phase(r, d, x, cap, qp, sol)
    % Recover the upper/witness plan, then check true lower-level tracking.
    a = d.exact;
    core = d.core;
    o = d.options;
    nr = d.r;
    q = d.q;
    scale = qp.scale;
    rangeNull = qp.rangeNull;
    zeroParticular = qp.zeroParticular;
    zeroBasis = qp.zeroBasis;
    if cap == 0
        w = zeroParticular + zeroBasis * sol;
        v = zeros(q, 1);
        xi = scale * a.Jr * w;
    elseif ~isempty(rangeNull)
        % Recover directly in physical upper coordinates. Forming w here
        % would reintroduce the O(1/scale) null-direction cancellation.
        v = sol(nr + (1:q));
        xi = a.Jr * (rangeNull.center + rangeNull.map * sol(1:nr));
    else
        w = sol(1:nr);
        v = sol(nr + (1:q));
        xi = scale * a.Jr * w;
    end
    y = d.Ax * x + d.F * xi;
    W = a.Dw * y + scale * a.Kw * v;
    U = d.DL * x + d.T * xi;
    TH = d.ThetaGain * xi;
    grad = core.lower.H * U + core.lower.Cx * x;
    if norm(core.lower.Ctheta * TH - grad, inf) > 1e-10 * max(1, norm(grad, inf))
        TH = core.lower.Ctheta \ grad;
    end
    trackingOK = false;
    if o.FastTracking
        lowerCost = core.lower;
        [trackingOK, primal, stationarity] = bmpc_qp_unconstrained_check(lowerCost.H, lowerCost.Cx * x - lowerCost.Ctheta * TH, ...
            lowerCost.A, lowerCost.b0 + lowerCost.Bx * x, U, o.LinearTolerance, min(1e-9, o.KKTTolerance));
    end
    if trackingOK
        tracking = struct('accepted', true, 'z', U, 'primal', primal, 'stationarity', stationarity, ...
            'source', 'exact_feasible_tracking', 'numericCall', false);
    else
        tracking = d.lowerService.solve(x, TH);
        tracking.source = 'numeric_tracking';
    end
    r.tracking = tracking;
    if ~tracking.accepted
        r.status = 'tracking_failed';
    end
end

function r = exact_applied_certificate_phase(r, d, x, U, W, TH, cap, capTol, sqp)
    % The original physical rows and Lyapunov witness, after real lower tracking.
    core = d.core;
    o = d.options;
    tracking = r.tracking;
    Uactual = tracking.z;
    y = core.plant.A * x + core.plant.B * (core.plant.E0 * Uactual);
    J = bmpc_hf_witness_cost(d, W, y);
    low = core.lower;
    G = [core.lower.A; core.upper.A];
    Gx = [core.lower.Bx; core.upper.Bx];
    g0 = [core.lower.b0; core.upper.b0];
    linear = max([0; G * Uactual-Gx * x-g0; low.A * W-low.Bx * y-low.b0]);
    cascade = norm(Uactual - U, inf);
    span = norm(TH - d.M * (d.M' * TH), inf);
    r.accepted = all(isfinite([U; W; TH; Uactual; y; J])) && linear <= o.LinearTolerance && J <= cap + capTol && ...
        cascade <= 10 * o.LinearTolerance && span <= 10 * o.LinearTolerance;
    r.U = U;
    r.Uactual = Uactual;
    r.W = W;
    r.TH = TH;
    r.u = core.plant.E0 * Uactual;
    r.xnext = y;
    r.appliedWitnessCost = J;
    r.appliedWitnessResidual = J - cap;
    r.cascadeError = cascade;
    r.referenceSpanError = span;
    r.linearViolation = linear;
    r.optimal = r.accepted && sqp.optimal;
    upperCost = core.upper;
    r.upperObjective = 0.5 * U' * upperCost.H * U + U' * (upperCost.Cx * x + upperCost.f0) + 0.5 * x' * upperCost.Y * x + upperCost.linearAtX' * x;
    r.f = r.upperObjective;
    r.stageCost = BmpcEconomicStageCost(core.upper, x, r.u, y, core.steady.x, core.steady.u);
    if r.accepted
        r.status = 'QCQP_certified';
    else
        r.status = 'QCQP_postcheck_failed';
    end
end

function r = exact_retain_rejection(r, sqp, options, x, cap, qp)
    % Keep complete solver/supplied-model evidence on ALL rejected SQP routes.
    a = struct('options', options);
    scale = qp.scale;
    objectiveScale = qp.objectiveScale;
    snapshot = struct('Schema', 'BMPC-DirectSQPFailure-v1', ...
        'Trigger', 'controller-rejection', 'controllerStatus', r.status, ...
        'suppliedModel', sqp.model, 'options', a.options, ...
        'rawPoint', sqp.rawPoint, 'exitflag', sqp.exitflag, ...
        'output', sqp.output, 'lambda', sqp.lambda, 'kkt', sqp.kkt, ...
        'state', x, 'valueCap', cap, 'stateScale', scale, 'objectiveScale', objectiveScale, ...
        'linearViolation', r.linearViolation, ...
        'appliedWitnessResidual', r.appliedWitnessResidual, ...
        'cascadeError', r.cascadeError, 'referenceSpanError', r.referenceSpanError);
    if isempty(r.qcqp.attempts)
        r.qcqp.failureSnapshot = snapshot;
    else
        r.qcqp.attempts(1).failureSnapshot = snapshot;
    end
end

function r = exact_empty_record(qcqpOptions)
    % Return the QCQP solution and numerical acceptance evidence.
    r = struct('accepted', false, 'status', 'QCQP_not_solved', 'U', [], 'Uactual', [], 'W', [], 'TH', [], 'u', [], 'xnext', [], 'f', NaN, ...
        'value', [], 'valueCap', NaN, 'appliedWitnessCost', NaN, 'appliedWitnessResidual', NaN, ...
        'cascadeError', NaN, 'referenceSpanError', NaN, 'linearViolation', NaN, 'stageCost', NaN, ...
        'p2Certified', false, 'p2', [], 'anchor', [], 'segment', [], 'endpointValue', [], 'tracking', [], ...
        'optimal', false, 'solver', 'fmincon-sqp-qcqp', 'timing', struct('Total_ms', 0));
    r.qcqp = struct('called', false, 'exitflag', NaN, 'output', struct(), 'lambda', [], ...
        'options', qcqpOptions, ...
        'stateScale', NaN, 'objectiveScale', NaN, 'zeroCapRank', NaN, 'zeroCapNullity', NaN, ...
        'zeroCapConsistencyResidual', NaN, 'upperDecisionDimension', NaN, ...
        'objectiveRepresentation', 'direct-quadratic', ...
        'attempts', struct('exitflag', {}, 'output', {}));
end
