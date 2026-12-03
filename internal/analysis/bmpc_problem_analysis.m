function analyzed = bmpc_problem_analysis(problem, methodSpec, settings)
    %BMPC_PROBLEM_ANALYSIS Prepare the equilibrium and terminal-set design.
    % Compute Z for ker([I-A,-B]), the steady economic target, terminal DARE
    % cost, and conditions for a local LQR Lyapunov certificate.

    %% A. Terminal policy and admissibility of the local LQR proof.
    terminalPolicy = char(problem.lower.terminalDesign.method);
    N = double(problem.N);
    n = size(problem.model.A, 1);
    m = size(problem.model.B, 2);
    % Both DARE terminal policies can admit a local fixed-reference LQR
    % certificate. This is distinct from the selected online value solver.
    localProofEligible = false;
    try
        validate_local_lqr_scope(problem, n, m, N);
        localProofEligible = true;
    catch err
        localRequired = strcmp(terminalPolicy, 'dare-given-polytope') && methodSpec.stabilizing;
        if localRequired || ~any(strcmp(err.identifier, ...
                {'BMPC:LQRRegionScope', 'BMPC:BoundOrder'}))
            rethrow(err);
        end
    end

    %% B. Equilibrium manifold: S = [I - A, -B], im(Z) = ker(S).
    % External BmpcPrepareSteadyState solves the constrained economic QP in theta.
    steady = BmpcPrepareSteadyState(problem);
    % The economic optimum and prescribed stability equilibrium may differ.
    target = struct('x', steady.x, 'u', steady.u, 'theta', steady.theta);
    if isfield(problem, 'stabilityTarget') && ~isempty(problem.stabilityTarget)
        % Preserve the economic steady-state solution when a stability target is given.
        point = problem.stabilityTarget;
        Z = [steady.Zx; steady.Zu];
        if isfield(point, 'theta')
            theta = double(point.theta(:));
        else
            theta = Z \ [double(point.x(:)); double(point.u(:))];
        end
        target.theta = theta;
        target.x = steady.Zx * theta;
        target.u = steady.Zu * theta;
        if ~isfield(point, 'theta')
            supplied = [double(point.x(:)); double(point.u(:))];
            assert(norm(Z * theta - supplied, inf) <= 1e-8 * max(1, norm(supplied, inf)), ...
                'BMPC:StabilityTarget', 'The stability target must be a plant equilibrium.');
            % Retain the specified physical equilibrium without coordinate roundoff.
            target.x = double(point.x(:));
            target.u = double(point.u(:));
        end
    end
    if methodSpec.stabilizing && methodSpec.blocked
        thetaTarget = kron(ones(N, 1), target.theta(:));
        basis = settings.blockingMatrix;
        assert(norm(thetaTarget - basis * (basis \ thetaTarget), inf) <= 1e-9 * max(1, norm(thetaTarget, inf)), ...
            'BMPC:StabilizingBlocking', 'The stabilizing reference subspace must contain the target reference.');
    end

    %% C. Terminal DARE and local/invariant terminal inequalities.
    % External BmpcDesignTerminal constructs P, K, Hf, hf and optional LP proof.
    verifyTerminal = strcmp(terminalPolicy, 'dare-invariant-polytope') && methodSpec.stabilizing && settings.successorValue.verifyTerminal;
    terminal = BmpcDesignTerminal(problem.model, problem.lower, ...
        struct('VerifyTerminal', verifyTerminal, 'EquilibriumState', target.x, 'EquilibriumInput', target.u));
    analyzed = struct('steady', steady, 'target', target, 'terminal', terminal, ...
        'localProofEligible', localProofEligible);
    if strcmp(terminalPolicy, 'dare-given-polytope') && methodSpec.stabilizing
        b = problem.lower.constraints.bounds;
        assert(all(b.uMin(:) < target.u(:)) && all(b.uMax(:) > target.u(:)), ...
            'BMPC:LQRRegionScope', 'Stabilizing local proof requires the equilibrium input strictly inside the input box.');
    end
end

function validate_local_lqr_scope(cfg, n, m, N)
    lo = cfg.lower;
    up = cfg.upper;
    given = strcmp(char(lo.terminalDesign.method), 'dare-given-polytope');
    allowedLower = {'bounds', 'terminal'};
    if ~given
        allowedLower = {'bounds', 'stage', 'terminalSeed'};
    end
    assert(all(ismember(fieldnames(lo.constraints), allowedLower)) && ...
        isfield(lo.constraints, 'bounds') && ...
        ( ~given || isfield(lo.constraints, 'terminal')) && ...
        ( given || (isfield(lo.constraints, 'stage') && ...
            isfield(lo.constraints, 'terminalSeed'))) && ...
        all(ismember(fieldnames(up.constraints), {'bounds', 'stage'})), ...
        'BMPC:LQRRegionScope', ...
        'Local proof supports input boxes, state-only lower stages/terminal sets, and upper next-state rows.');
    b = lo.constraints.bounds;
    assert(all(isfield(b, {'uMin', 'uMax'})) && all(ismember(fieldnames(b), {'uMin', 'uMax', 'inputCoordinates'})) && ...
        (~isfield(b, 'inputCoordinates') || strcmp(char(b.inputCoordinates), 'decision')) && ...
        numel(b.uMin) == m && numel(b.uMax) == m && all(isfinite([b.uMin(:); b.uMax(:)])) && ...
        all(b.uMin(:) < b.uMax(:)), 'BMPC:LQRRegionScope', 'Local LQR proof requires finite ordered decision-input bounds.');
    if given
        term = lo.constraints.terminal;
        assert(isfield(term, 'A') && isfield(term, 'b') && ...
            size(term.A, 2) == n && size(term.A, 1) == numel(term.b), ...
            'BMPC:LQRRegionScope', 'Invalid lower terminal constraints.');
        assert(~isfield(term, 'Cu') || isempty(term.Cu) || ~any(term.Cu(:)), ...
            'BMPC:LQRRegionScope', 'Local proof requires state-only terminal inequalities.');
    else
        seed = lo.constraints.terminalSeed;
        assert(all(isfield(seed, {'A', 'b'})) && ...
            size(seed.A, 2) == n && size(seed.A, 1) == numel(seed.b), ...
            'BMPC:LQRRegionScope', 'Invalid invariant terminal seed.');
    end
    if isfield(lo.constraints, 'stage')
        st = lo.constraints.stage;
        assert(isscalar(st) && all(isfield(st, {'Cx', 'c'})) && ...
            all(ismember(fieldnames(st), {'Cx', 'c', 'Cu', 'stateTime', 'steps'})) && ...
            (~isfield(st, 'Cu') || isempty(st.Cu) || ~any(st.Cu(:))) && ...
            (~isfield(st, 'stateTime') || strcmp(char(st.stateTime), 'next')) && ...
            (~isfield(st, 'steps') || isequal(st.steps(:).', 1:N)) && ...
            size(st.Cx, 2) == n && numel(st.c) == size(st.Cx, 1), ...
            'BMPC:LQRRegionScope', 'Local proof requires state-only all-step lower inequalities.');
    end
    % The modified paper value adds the initial Q weight once. Q0=0 (Toy)
    % or Q0=Q (Quadrotor) both give V_L(e)=0.5*e''*P*e locally.
    if isfield(lo.cost, 'Q0') && any(lo.cost.Q0(:))
        Q0 = double(lo.cost.Q0);
        Q = double(lo.cost.Q);
        assert(norm(Q0 - Q, 'fro') <= 1e-12 * max(1, norm(Q, 'fro')), ...
            'BMPC:LQRRegionScope', ...
            'Local proof supports Q0=0 or Q0=Q; both yield the modified paper value.');
    end
    assert(~any(ismember(fieldnames(lo.cost), ...
        {'linearU', 'stageLinear', 'terminalLinear', 'referenceState', ...
        'referenceInput', 'terminalReferenceState'})), ...
        'BMPC:LQRRegionScope', 'Local LQR proof requires a pure quadratic fixed-reference lower cost.');
    assert(~isfield(lo.cost, 'inputCoordinates') || strcmp(char(lo.cost.inputCoordinates), 'decision'), ...
        'BMPC:LQRRegionScope', 'Local LQR proof uses decision-input coordinates.');
    % Test the local level set against every upper inequality.
    validate_local_lqr_upper_constraints(up.constraints, n, N);
end

function validate_local_lqr_upper_constraints(c, n, N)
    assert(isstruct(c) && isscalar(c) && all(ismember(fieldnames(c), {'bounds', 'stage'})), ...
        'BMPC:LQRRegionScope', 'Only upper state box and next-state stage rows supported.');
    if isfield(c, 'bounds')
        b = c.bounds;
        assert(isscalar(b) && all(ismember(fieldnames(b), {'xMin', 'xMax'})), ...
            'BMPC:LQRRegionScope', 'Only upper state bounds are certified.');
        for key = {'xMin', 'xMax'}
            name = key{1};
            if isfield(b, name)
                v = b.(name);
                assert(numel(v) == n, 'BMPC:LQRRegionScope', 'Upper state bound has wrong dimension.');
            end
        end
        lo = -inf(n, 1);
        hi = inf(n, 1);
        if isfield(b, 'xMin') && ~isempty(b.xMin)
            lo = b.xMin(:);
        end
        if isfield(b, 'xMax') && ~isempty(b.xMax)
            hi = b.xMax(:);
        end
        assert(all(lo < inf) && all(hi > -inf) && all(lo <= hi), 'BMPC:BoundOrder', 'Invalid or reversed upper state bounds.');
    end
    if isfield(c, 'stage')
        s = c.stage;
        assert(isscalar(s) && all(isfield(s, {'Cx', 'c'})) && all(ismember(fieldnames(s), {'Cx', 'c', 'stateTime', 'steps'})) && ...
            (~isfield(s, 'stateTime') || strcmp(char(s.stateTime), 'next')) && ...
            (~isfield(s, 'steps') || isequal(s.steps(:).', 1:N)) && ...
            size(s.Cx, 2) == n && numel(s.c) == size(s.Cx, 1), ...
            'BMPC:LQRRegionScope', 'Only all-step next-state state rows supported.');
    end
end
