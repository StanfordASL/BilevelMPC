function result = bmpc_p1_sqp(core, lowerService, x, theta0, settings)
    %BMPC_P1_SQP Solve the original bilevel P1 with local SQP iterations.
    % min_Theta F_U(U_L*(Theta,x);x), subject to G_U(U_L*(Theta,x);x)<=0.
    % Lower MPC is a constrained QP; its derivative is active-set dependent.
    % SQP convergence is local and does not certify a global P1 optimum.
    d = core.dimensions;
    q = d.nU;
    x = x(:);
    assert(isnumeric(x) && isreal(x) && numel(x) == d.n && all(isfinite(x)), ...
        'BMPC:P1State', 'P1 requires a finite physical state.');
    % Empty seed requests the zero physical reference; the caller always
    % supplies solver settings and a seed argument.
    if isempty(theta0)
        theta0 = zeros(q, 1);
    end
    theta0 = theta0(:);
    assert(isnumeric(theta0) && isreal(theta0) && numel(theta0) == q && all(isfinite(theta0)), ...
        'BMPC:P1Seed', 'P1 seed must be a finite full physical reference.');
    assert(isstruct(settings) && isscalar(settings), ...
        'BMPC:P1Settings', 'P1 solver settings must be a scalar struct.');
    profile = BmpcStationaritySolverProfiles();
    defaults = profile.Solver;
    keys = {'MaxIterations', 'OptimalityTolerance', 'ConstraintTolerance', 'StepTolerance'};
    for k = 1:numel(keys)
        key = keys{k};
        if isfield(settings, key)
            defaults.(key) = settings.(key);
        end
        value = defaults.(key);
        assert(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0, ...
            'BMPC:P1Settings', 'P1 solver tolerances and iteration cap must be positive.');
    end
    assert(defaults.MaxIterations == fix(defaults.MaxIterations), ...
        'BMPC:P1Settings', 'MaxIterations must be an integer.');
    l = core.lower;
    u = core.upper;
    Lc = core.lower;
    Uc = core.upper;
    H = Lc.H;
    Ctheta = Lc.Ctheta;
    Lchol = chol(H, 'lower');
    bl = l.b0 + l.Bx * x;
    bu = u.b0 + u.Bx * x;
    linear = Uc.Cx * x + Uc.f0;
    offset = .5 * x.' * Uc.Y * x + Uc.stateLinear.' * x + Uc.constant;
    normalizedRows = max(1, sqrt(sum(l.A .^ 2, 2)));
    activeTol = max(1e-7, 10 * lowerService.options.LinearTolerance);
    multSlackTol = max(1e-6, 100 * lowerService.options.LinearTolerance);
    postTol = max(1e-6, 10 * lowerService.options.LinearTolerance);
    memoTheta = [];
    memo = [];
    options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'none', ...
        'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true, ...
        'MaxIterations', defaults.MaxIterations, ...
        'OptimalityTolerance', defaults.OptimalityTolerance, ...
        'ConstraintTolerance', defaults.ConstraintTolerance, ...
        'StepTolerance', defaults.StepTolerance);
    [theta, ~, exitflag, output] = fmincon(@objective, theta0, [], [], [], [], [], [], ...
        @constraints, options);
    point = evaluate(theta);
    U = point.U;
    lowerRes = l.A * U - bl;
    upperRes = u.A * U - bu;
    lv = max([0; lowerRes]);
    uv = max([0; upperRes]);
    accepted = exitflag > 0 && point.lower.accepted && ...
        all(isfinite([theta; U; point.value])) && ...
        lv <= postTol && uv <= postTol;
    status = 'local_sqp_rejected';
    if accepted
        status = 'completed';
    end
    info = struct('exitflag', exitflag, 'output', output, ...
        'accepted', accepted, 'solver', 'fmincon-sqp', ...
        'maxLowerViolation', lv, 'maxUpperViolation', uv, ...
        'lowerQP', point.lower, 'activeRows', point.activeRows, ...
        'activeRank', point.activeRank, 'sensitivitySource', 'rank-revealing-qr', ...
        'originalLowerQP', true, 'originalUpperCost', true);
    result = struct('Theta', theta, 'U', U, 'value', point.value, ...
        'accepted', accepted, 'status', status, 'info', info, ...
        'lowerResidual', lowerRes, 'upperResidual', upperRes, ...
        'maxLowerViolation', lv, 'maxUpperViolation', uv);

    function [f, g] = objective(t)
        p = evaluate(t);
        f = p.value;
        g = p.gradient;
    end

    function [c, ceq, gc, gceq] = constraints(t)
        p = evaluate(t);
        c = p.c;
        ceq = [];
        gc = p.gc;
        gceq = [];
    end

    function p = evaluate(t)
        % Evaluate the lower-QP sensitivity at the current active set.
        t = t(:);
        if ~isempty(memo) && isequal(t, memoTheta)
            p = memo;
            return;
        end
        low = lowerService.solve(x, t);
        if ~low.accepted
            error('BMPC:P1LowerQP', ...
                'The original constrained lower QP was rejected during P1 SQP.');
        end
        W = low.z;
        slack = (l.A * W - bl) ./ normalizedRows;
        mu = zeros(size(slack));
        if isfield(low, 'mu') && numel(low.mu) == numel(slack)
            mu = low.mu(:);
        end
        active = (slack >= -activeTol) | ...
            ((mu > 1e-8) & (slack >= -multSlackTol));
        normals = l.A(active, :).';
        [sensitivity, rankActive] = bmpc_p1_active_sensitivity(Lchol, Ctheta, normals);
        p = struct('U', W, 'lower', low, 'value', ...
            .5 * W.' * Uc.H * W + linear.' * W + offset, ...
            'gradient', sensitivity.' * (Uc.H * W + linear), ...
            'c', u.A * W - bu, 'gc', (u.A * sensitivity).', ...
            'activeRows', find(active).', 'activeRank', rankActive);
        memoTheta = t;
        memo = p;
    end
end

function [D, activeRank] = bmpc_p1_active_sensitivity(L, Ctheta, activeNormals)
    %BMPC_P1_ACTIVE_SENSITIVITY Fixed-active-set lower-QP derivative.
    % For H=L*L', project D=H^{-1}Ctheta onto the active-constraint
    % nullspace in the H metric, using rank-revealing QR.
    % The local derivative is undefined at an active-set switch; this routine
    % only supplies the derivative of a selected fixed-active-set QP.
    n = size(L, 1);
    assert(isequal(size(L), [n n]) && size(Ctheta, 1) == n && ...
        size(activeNormals, 1) == n, ...
        'BMPC:P1SensitivityDimensions', 'Active-set sensitivity dimensions differ.');
    W = L \ Ctheta;
    activeRank = 0;
    if isempty(activeNormals)
        D = L' \ W;
        return;
    end
    % Three outputs retain column pivoting; 'econ' is the supported MATLAB form.
    [Q, R, ~] = qr(L \ activeNormals, 'econ', 'vector');
    d = abs(diag(R));
    if ~isempty(d)
        activeRank = sum(d > max(1e-10 * d(1), 100 * eps(max(1, d(1)))));
    end
    Q = Q(:, 1:activeRank);
    D = L' \ (W - Q * (Q.' * W));
end
