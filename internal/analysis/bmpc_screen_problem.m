function bmpc_screen_problem(problem, request)
    %BMPC_SCREEN_PROBLEM Validate public model data and explicitly supplied options.
    % All physical constraints must be affine inequalities in (x,U).
    % Default selection and cross-field preparation checks follow in the resolver.

    %% A. Physical LTI model, horizon and upper/lower QP dimensions.
    assert(isstruct(problem) && isscalar(problem) && all(isfield(problem, {'model', 'lower', 'upper'})), ...
        'BMPC:PhysicalConfigRequired', 'Supply a physical MPC problem.');
    % Accept only the public physical-problem fields.
    allowedProblem = {'model', 'lower', 'upper', 'N', 'SampleTime', 'steadyState', 'stabilityTarget'};
    unknown = setdiff(fieldnames(problem), allowedProblem);
    assert(isempty(unknown), 'BMPC:PhysicalConfigRequired', 'Unknown physical problem field(s): %s.', strjoin(unknown, ', '));
    [n, m, dt] = validate_lti_and_layers(problem);
    N = resolve_horizon(problem);
    screen_constraint_layer(problem.lower.constraints, n, m, N);
    screen_constraint_layer(problem.upper.constraints, n, m, N);
    assert(isfield(problem.lower.constraints, 'bounds') && ...
        all(isfield(problem.lower.constraints.bounds, {'uMin', 'uMax'})), ...
        'BMPC:InputBounds', 'Current lower tracking interface requires physical input bounds.');

    %% B. Quadratic costs and lower tracking objective.
    % Screen Q/R/P before assembling any finite-horizon QP.
    screen_cost(problem.lower.cost, n, m, N, false);
    screen_cost(problem.upper.cost, n, m, N, true);
    screen_lower_tracking_cost(problem.lower.cost, n, m);
    assert(isfield(problem.lower, 'terminalDesign') && isstruct(problem.lower.terminalDesign) && ...
        isscalar(problem.lower.terminalDesign) && isfield(problem.lower.terminalDesign, 'method'), ...
        'BMPC:TerminalPolicy', 'Specify lower.terminalDesign.method.');
    terminalMethod = char(problem.lower.terminalDesign.method);
    % Validate the lower terminal cost/set design.
    assert(any(strcmp(terminalMethod, {'dare-given-polytope', 'dare-invariant-polytope'})), ...
        'BMPC:TerminalPolicy', 'Unsupported terminal design policy %s.', terminalMethod);

    %% C. Method-specific reference, stability and numerical options.
    % Only validate here; bmpc_resolve_settings owns numerical defaults.
    methodSpec = request.methodSpec;
    exact = methodSpec.exact;
    feasible = methodSpec.feasible;
    stabilizing = methodSpec.stabilizing;
    blocked = methodSpec.blocked;
    isLocal = strcmp(terminalMethod, 'dare-given-polytope');
    allowPreparation = stabilizing && (~isLocal || feasible);
    screen_request(request, allowPreparation, exact);
    % Parser has already normalized public flat Alpha/Gamma to decrease.
    % M selects a reference-blocked method; Alpha/Gamma apply only to h/hf.
    assert(blocked || ~isfield(request, 'M'), ...
        'BMPC:RequestOptions', 'M is accepted only by P2M/P2hM/P2hfM.');
    assert(stabilizing || ~isfield(request, 'decrease'), ...
        'BMPC:RequestOptions', 'Alpha/Gamma are accepted only by P2h/P2hM/P2hf/P2hfM.');
    if exact
        screen_qcqp_options(request);
    end
    if ~isLocal && stabilizing
        validate_successor_value_config(problem, n, m);
    end
    if isfield(request, 'decrease')
        dec = request.decrease;
        assert(isstruct(dec) && isscalar(dec), 'BMPC:DecreaseOptions', 'decrease must be a scalar struct.');
        assert(all(ismember(fieldnames(dec), {'Alpha', 'Gamma'})), 'BMPC:DecreaseOptions', 'decrease accepts only Alpha and Gamma.');
        if isfield(dec, 'Alpha')
            validateattributes(dec.Alpha, {'numeric'}, {'scalar', 'real', 'finite', '>', 0, '<', 1});
        end
        if isfield(dec, 'Gamma')
            gamma = dec.Gamma;
            isAuto = (ischar(gamma) && isrow(gamma) && strcmp(gamma, 'auto')) || ...
                (isstring(gamma) && isscalar(gamma) && ~ismissing(gamma) && gamma == "auto");
            if ~isAuto
                validateattributes(gamma, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
            end
        end
    end
    if stabilizing
        assert(isfield(request, 'decrease') && isfield(request.decrease, 'Alpha'), 'BMPC:DecreaseRequired', ...
            'P2h/P2hf methods require Alpha in (0,1); Gamma is optional.');
    end
    if blocked
        assert(isfield(request, 'M') && isnumeric(request.M) && isreal(request.M) && ~isempty(request.M) && ...
            size(request.M, 1) == N * m && all(isfinite(request.M(:))) && rank(request.M) == size(request.M, 2), ...
            'BMPC:BlockingBasis', 'Methods containing M require a finite full-column-rank (N*m)-by-r reference basis.');
    end
    if isfield(problem, 'stabilityTarget') && ~isempty(problem.stabilityTarget)
        point = problem.stabilityTarget;
        assert(isstruct(point) && isscalar(point) && ...
            (isfield(point, 'theta') || all(isfield(point, {'x', 'u'}))), ...
            'BMPC:StabilityTarget', 'Specify stabilityTarget.theta or stabilityTarget.x and .u.');
        if isfield(point, 'theta')
            validateattributes(point.theta, {'numeric'}, {'real', 'finite', 'vector', 'numel', m});
        else
            validateattributes(point.x, {'numeric'}, {'real', 'finite', 'vector', 'numel', n});
            validateattributes(point.u, {'numeric'}, {'real', 'finite', 'vector', 'numel', m});
        end
    end
    if isfield(problem, 'steadyState')
        st = problem.steadyState;
        assert(isstruct(st) && isscalar(st), 'BMPC:SteadyBasis', 'steadyState must be a scalar struct.');
        if isfield(st, 'basis') && ~isempty(st.basis)
            Z = st.basis;
            assert(isnumeric(Z) && isreal(Z) && isequal(size(Z), [n+m, m]) && all(isfinite(Z(:))), ...
                'BMPC:SteadyBasis', 'Supply a finite real (n+m)-by-m steady basis.');
        end
    end

    %% D. Solver numerical tolerances (screening, not optimization).
    if isfield(request, 'solverOptions')
        o = request.solverOptions;
        assert(isstruct(o) && isscalar(o), ...
            'BMPC:StationaritySolver', 'solverOptions must be a scalar struct.');
        % Unknown solver option names are rejected.
        allowed = {'ConstraintTolerance', 'OptimalityTolerance', 'StepTolerance', 'MaxIterations', 'Verbose'};
        unknown = setdiff(fieldnames(o), allowed);
        assert(isempty(unknown), 'BMPC:StationaritySolver', ...
            'Unknown solverOptions field(s): %s.', strjoin(unknown, ', '));
        for key = {'ConstraintTolerance', 'OptimalityTolerance', 'StepTolerance'}
            name = key{1};
            if isfield(o, name)
                value = o.(name);
                assert(isnumeric(value) && isscalar(value) && isreal(value) && ...
                    isfinite(value) && value > 0, ...
                    'BMPC:StationaritySolver', 'Invalid solverOptions.%s.', name);
            end
        end
        if isfield(o, 'MaxIterations')
            value = o.MaxIterations;
            assert(isnumeric(value) && isscalar(value) && isreal(value) && ...
                isfinite(value) && value >= 1 && value == fix(value), ...
                'BMPC:StationaritySolver', 'Invalid solverOptions.MaxIterations.');
        end
        if isfield(o, 'Verbose')
            validateattributes(o.Verbose, {'logical', 'numeric'}, {'scalar', 'binary'});
        end
    end
    if stabilizing
        screen_preparation_options(request, n);
    end
end

function screen_preparation_options(request, n)
    % Check requested offline preparation and successor-value options.
    if ~isfield(request, 'preparation')
        return;
    end
    prep = request.preparation;
    assert(isstruct(prep) && isscalar(prep), 'BMPC:RequestOptions', 'preparation must be a scalar struct.');
    allowed = {'InitialState', 'Duration', 'Advanced', 'Offline', 'VerifyTerminal'};
    assert(all(ismember(fieldnames(prep), allowed)), 'BMPC:RequestOptions', 'Unknown preparation option.');
    if isfield(prep, 'InitialState')
        validateattributes(prep.InitialState, {'numeric'}, {'real', 'finite', 'vector', 'numel', n});
    end
    if isfield(prep, 'VerifyTerminal')
        validateattributes(prep.VerifyTerminal, {'logical', 'numeric'}, {'scalar', 'binary'});
    end
    if isfield(prep, 'Offline')
        off = prep.Offline;
        assert(isstruct(off) && isscalar(off), 'BMPC:RequestOptions', 'preparation.Offline must be a scalar struct.');
        assert(all(ismember(fieldnames(off), {'BuildValueMap', 'MaxSeedQPs'})), ...
            'BMPC:RequestOptions', 'Unknown preparation.Offline option.');
        if isfield(off, 'BuildValueMap')
            validateattributes(off.BuildValueMap, {'logical', 'double'}, {'scalar', 'binary'});
        end
    end
    if isfield(prep, 'Advanced')
        advanced = prep.Advanced;
        assert(isstruct(advanced) && isscalar(advanced), 'BMPC:RequestOptions', 'preparation.Advanced must be a scalar struct.');
        allowedAdvanced = {'TryUnconstrainedAnchor', 'EllipsoidMaxIterations'};
        assert(all(ismember(fieldnames(advanced), allowedAdvanced)), ...
            'BMPC:RequestOptions', 'Unknown preparation.Advanced option.');
        for key = fieldnames(advanced).'
            name = key{1};
            value = advanced.(name);
            if strcmp(name, 'EllipsoidMaxIterations')
                validateattributes(value, {'numeric'}, {'scalar', 'integer', '>=', 1, '<=', 10000000});
            else
                validateattributes(value, {'logical', 'double'}, {'scalar', 'binary'});
            end
        end
    end
end

function N = resolve_horizon(cfg)
    assert(isfield(cfg, 'N'), 'BMPC:StationarityHorizon', 'Specify prediction horizon N.');
    N = cfg.N;
    validateattributes(N, {'numeric'}, {'scalar', 'integer', 'positive', 'finite', 'real'});
    N = double(N);
end

function screen_request(request, allowPreparation, needsExact)
    % Exact h/hM uses the convex-QCQP SQP option set.
    if isfield(request, 'qcqpOptions') && ~needsExact
        error('BMPC:RequestOptions', ...
            'qcqpOptions applies only to exact P2h/P2hM.');
    end
    % Use the selected solver tolerances for either terminal design.
    allowed = {'methodSpec', 'M', 'decrease', 'solverOptions'};
    if allowPreparation
        allowed = [allowed, {'preparation'}];
    end
    if needsExact
        allowed = [allowed, {'qcqpOptions'}];
    end
    unknown = setdiff(fieldnames(request), allowed);
    assert(isempty(unknown), 'BMPC:RequestOptions', ...
        'Unsupported request field(s) for the requested methods/problem: %s.', strjoin(unknown, ', '));
end

function screen_qcqp_options(request)
    % Exact h/hM SQP termination and KKT acceptance use separate tolerances.
    allowed = {'ConstraintTolerance', 'OptimalityTolerance', 'StepTolerance', 'MaxIterations', ...
        'MaxFunctionEvaluations', 'Display', 'KKTTolerance'};
    if ~isfield(request, 'qcqpOptions')
        return;
    end
    user = request.qcqpOptions;
    assert(isstruct(user) && isscalar(user), 'BMPC:QCQPOptions', 'qcqpOptions must be a scalar struct.');
    keys = fieldnames(user);
    assert(all(ismember(keys, allowed)), 'BMPC:QCQPOptions', ...
        ['qcqpOptions accepts only ConstraintTolerance, OptimalityTolerance, StepTolerance, ', ...
    'MaxIterations, MaxFunctionEvaluations, Display and KKTTolerance.']);
    for j = 1:numel(keys)
        key = keys{j};
        value = user.(key);
        if strcmp(key, 'Display')
            assert((ischar(value) && isrow(value) && ~isempty(value)) || ...
                (isstring(value) && isscalar(value) && ~ismissing(value)), ...
                'BMPC:QCQPOptions', 'qcqpOptions.Display must be a text scalar.');
            value = char(value);
            assert(any(strcmp(value, {'none', 'off', 'final', 'iter'})), ...
                'BMPC:QCQPOptions', 'Unsupported qcqpOptions.Display value: %s.', value);
        else
            assert(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0, ...
                'BMPC:QCQPOptions', 'qcqpOptions.%s must be a finite positive real scalar.', key);
            if any(strcmp(key, {'MaxIterations', 'MaxFunctionEvaluations'}))
                assert(value == fix(value), 'BMPC:QCQPOptions', 'qcqpOptions.%s must be a positive integer.', key);
            end
        end
    end
end

function [n, m, dt] = validate_lti_and_layers(cfg)
    assert(isstruct(cfg.model) && isscalar(cfg.model) && all(isfield(cfg.model, {'A', 'B'})), ...
        'BMPC:StationarityConfig', 'model.A and model.B are required.');
    A = cfg.model.A;
    B = cfg.model.B;
    n = size(A, 1);
    m = size(B, 2);
    assert(n >= 1 && m >= 1 && isnumeric(A) && isreal(A) && isnumeric(B) && isreal(B) && isequal(size(A), [n n]) && isequal(size(B), [n m]) && ...
        all(isfinite([A(:); B(:)])), 'BMPC:StationarityConfig', 'Invalid discrete-time LTI dimensions.');
    dt = NaN;
    if isfield(cfg, 'SampleTime')
        dt = cfg.SampleTime;
        validateattributes(dt, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
    end
    assert(isstruct(cfg.lower) && isscalar(cfg.lower) && isstruct(cfg.upper) && isscalar(cfg.upper) && ...
        isfield(cfg.lower, 'cost') && isfield(cfg.lower, 'constraints') && isfield(cfg.upper, 'cost') && isfield(cfg.upper, 'constraints'), ...
        'BMPC:StationarityConfig', 'Both layers need cost and constraints.');

end

function validate_successor_value_config(cfg, n, m)
    % Check physical data required by the selected terminal design.
    L = cfg.lower.constraints;
    assert(isfield(L, 'stage') && isfield(L, 'terminalSeed') && isfield(L, 'bounds'), ...
        'BMPC:ValueTerminal', 'Invariant terminal construction requires lower stage, terminalSeed and input bounds.');
    st = L.stage;
    seed = L.terminalSeed;
    bo = L.bounds;
    assert(isscalar(st) && isfield(st, 'Cx') && isfield(st, 'c') && ...
        size(st.Cx, 2) == n && numel(st.c) == size(st.Cx, 1) && ...
        (~isfield(st, 'stateTime') || strcmp(char(st.stateTime), 'next')) && ...
        ~isfield(st, 'Cu') && ~isfield(st, 'Ex'), ...
        'BMPC:ValueTerminal', 'Invariant design uses lower next-state-only inequalities.');
    % An invariant-polytope terminal design requires a nonempty seed set.
    assert(~isempty(seed), 'BMPC:ValueTerminal', 'Invariant design requires terminalSeed.A*x<=b.');
    assert(isscalar(bo) && all(isfield(bo, {'uMin', 'uMax'})) && ...
        numel(bo.uMin) == m && numel(bo.uMax) == m && ...
        all(isfinite([bo.uMin(:); bo.uMax(:)])) && all(bo.uMin(:) < bo.uMax(:)), ...
        'BMPC:ValueTerminal', 'Invariant design requires finite ordered physical input bounds.');
end

function screen_cost(cost, n, m, N, checkTerminal)
    assert(isstruct(cost) && isscalar(cost) && all(isfield(cost, {'Q', 'R'})), 'BMPC:CostMatrix', 'Both layers require Q and R.');
    assert(all(ismember(fieldnames(cost), {'Q', 'R', 'P', 'Q0', 'referenceState', 'terminalReferenceState', 'referenceInput', ...
        'terminalLinear', 'linearU', 'stageLinear', 'inputCoordinates'})), 'BMPC:CostFields', 'Unknown or derived-only cost field.');
    screen_weight(cost.Q, n, 'Q', false);
    screen_weight(cost.R, m, 'R', true);
    if checkTerminal
        assert(isfield(cost, 'P'), 'BMPC:CostMatrix', 'Upper P is required.');
        screen_weight(cost.P, n, 'P', false);
    end
    if isfield(cost, 'Q0') && ~isempty(cost.Q0)
        screen_weight(cost.Q0, n, 'Q0', false);
    end
    keys = {'referenceState', 'terminalReferenceState', 'referenceInput', 'terminalLinear', 'linearU'};
    dims = [n, n, m, n, N * m];
    for j = 1:numel(keys)
        key = keys{j};
        if isfield(cost, key) && ~isempty(cost.(key))
            v = cost.(key);
            assert(isnumeric(v) && isreal(v) && numel(v) == dims(j) && ...
                all(isfinite(v(:))), 'BMPC:CostVector', 'Invalid cost vector %s.', key);
        end
    end
    if isfield(cost, 'inputCoordinates') && ~isempty(cost.inputCoordinates)
        assert(any(strcmp(char(cost.inputCoordinates), {'physical', 'decision'})), 'BMPC:CostInput', 'inputCoordinates must be physical or decision.');
    end
    bmpc_stage_linear_cost(cost, n, m);
end

function screen_weight(W, n, name, strict)
    assert(isnumeric(W) && isreal(W) && isequal(size(W), [n n]) && ...
        all(isfinite(W(:))), 'BMPC:CostMatrix', 'Invalid matrix %s.', name);
    W = double(W);
    assert(norm(W - W.', inf) <= 1e-10 * max(1, norm(W, inf)), ...
        'BMPC:CostSymmetry', '%s must be symmetric.', name);
    W = .5 * (W + W.');
    lam = min(eig(W));
    scale = max(1, norm(W, 2));
    if strict
        assert(lam > 1e-12 * scale, 'BMPC:CostConvexity', '%s must be positive definite.', name);
    else
        assert(lam >= -1e-10 * scale, 'BMPC:CostConvexity', '%s must be positive semidefinite.', name);
    end
end

function screen_lower_tracking_cost(c, n, m)
    % The lower terminal matrix P is computed from the DARE.
    assert(~isfield(c, 'P') || isempty(c.P), 'BMPC:LowerTerminalCostManaged', ...
        'lower.cost.P is derived by lower.terminalDesign.method; do not supply a separate P.');
    % The lower stage cost is purely quadratic tracking, with no affine U term.
    for key = {'referenceState', 'terminalReferenceState', 'referenceInput', 'terminalLinear', 'linearU'}
        name = key{1};
        if isfield(c, name) && ~isempty(c.(name))
            v = c.(name);
            assert(~any(v(:)), 'BMPC:LowerTrackingCost', 'Lower tracking cannot contain a fixed %s offset.', name);
        end
    end
    if isfield(c, 'stageLinear')
        stage = bmpc_stage_linear_cost(c, n, m);
        assert(~any([stage.x; stage.u; stage.xNext]), 'BMPC:LowerTrackingCost', 'Lower tracking does not support fixed affine stage costs.');
    end
end

function screen_constraint_layer(c, n, m, N)
    % Confirm stage/terminal inequality dimensions before horizon condensing.
    assert(isstruct(c) && isscalar(c), 'BMPC:ConstraintConfig', 'Constraint layer must be a scalar struct.');
    reject_physical_equalities(c);
    check_allowed_constraint_fields(c, {'bounds', 'stage', 'terminal', 'terminalSeed', 'condensed'});
    if isfield(c, 'bounds') && ~isempty(c.bounds)
        b = c.bounds;
        assert(isstruct(b) && isscalar(b), 'BMPC:ConstraintDimension', 'bounds must be a scalar struct.');
        check_allowed_constraint_fields(b, {'xMin', 'xMax', 'uMin', 'uMax', 'inputCoordinates'});
        groups = {'x', n; 'u', m};
        for group = 1:size(groups, 1)
            prefix = groups{group, 1};
            d = groups{group, 2};
            lo = [];
            hi = [];
            for kind = {'Min', 'Max'}
                key = [prefix kind{1}];
                if ~isfield(b, key) || isempty(b.(key))
                    continue;
                end
                v = b.(key);
                assert(isnumeric(v) && isreal(v) && isvector(v) && any(numel(v) == [d, N * d]) && all(~isnan(v(:))), ...
                    'BMPC:ConstraintDimension', 'Invalid bound %s.', key);
                v = v(:);
                if numel(v) == d
                    v = repmat(v, N, 1);
                end
                if strcmp(kind{1}, 'Min')
                    lo = v;
                else
                    hi = v;
                end
            end
            if ~isempty(lo) && ~isempty(hi)
                assert(all(lo <= hi), 'BMPC:BoundOrder', 'Lower bound exceeds upper bound.');
            end
        end
    end
    if isfield(c, 'stage') && ~isempty(c.stage)
        assert(isstruct(c.stage), 'BMPC:ConstraintDimension', 'stage must be a struct array.');
        for k = 1:numel(c.stage)
            s = c.stage(k);
            check_allowed_constraint_fields(s, {'Cx', 'Cu', 'c', 'stateTime', 'steps'});
            for spec = {'Cx', 'Cu', 'c'; n, m, 0}
                key = spec{1};
                d = spec{2};
                if ~isfield(s, key) || isempty(s.(key))
                    continue;
                end
                v = s.(key);
                if d == 0
                    valid = isnumeric(v) && isreal(v) && isvector(v) && all(isfinite(v(:)));
                else
                    valid = isnumeric(v) && isreal(v) && ismatrix(v) && size(v, 2) == d && all(isfinite(v(:)));
                end
                assert(valid, 'BMPC:ConstraintDimension', 'Invalid stage coefficient %s.', key);
            end
            check_group_rows(s, 'Cx', 'Cu', 'c');
            if isfield(s, 'stateTime')
                assert(any(strcmp(char(s.stateTime), {'pre', 'next'})), 'BMPC:ConstraintDimension', 'Invalid stage stateTime.');
            end
            if isfield(s, 'steps')
                v = s.steps;
                assert(isnumeric(v) && isreal(v) && isvector(v) && all(isfinite(v(:))) && all(v(:) == fix(v(:))) && ...
                    all(v(:) >= 1 & v(:) <= N), 'BMPC:ConstraintDimension', 'Stage steps outside horizon.');
            end
        end
    end
    if isfield(c, 'terminal') && ~isempty(c.terminal)
        s = c.terminal;
        assert(isstruct(s) && isscalar(s), 'BMPC:ConstraintDimension', 'terminal must be a scalar struct.');
        check_allowed_constraint_fields(s, {'A', 'Cu', 'b'});
        for spec = {'A', 'Cu', 'b'; n, m, 0}
            key = spec{1};
            d = spec{2};
            if ~isfield(s, key) || isempty(s.(key))
                continue;
            end
            v = s.(key);
            if d == 0
                valid = isnumeric(v) && isreal(v) && isvector(v) && all(isfinite(v(:)));
            else
                valid = isnumeric(v) && isreal(v) && ismatrix(v) && size(v, 2) == d && all(isfinite(v(:)));
            end
            assert(valid, 'BMPC:ConstraintDimension', 'Invalid terminal coefficient %s.', key);
        end
        check_group_rows(s, 'A', 'Cu', 'b');
    end
    if isfield(c, 'condensed') && ~isempty(c.condensed)
        s = c.condensed;
        assert(isstruct(s) && isscalar(s), 'BMPC:ConstraintDimension', 'condensed must be a scalar struct.');
        check_allowed_constraint_fields(s, {'AU', 'b0', 'Bx'});
        for k = {'AU'}
            name = k{1};
            if ~isfield(s, name) || isempty(s.(name))
                continue;
            end
            v = s.(name);
            assert(isnumeric(v) && isreal(v) && size(v, 2) == N * m && all(isfinite(v(:))), ...
                'BMPC:ConstraintDimension', 'Invalid condensed %s.', name);
        end
        groups = {'AU', 'b0', 'Bx'};
        for group = 1:size(groups, 1)
            Akey = groups{group, 1};
            bkey = groups{group, 2};
            Bkey = groups{group, 3};
            rows = 0;
            if isfield(s, Akey)
                rows = size(s.(Akey), 1);
            end
            if isfield(s, bkey)
                v = s.(bkey); assert(isnumeric(v) && isreal(v) && numel(v) == rows && all(isfinite(v(:))), ...
                    'BMPC:ConstraintDimension', 'Invalid condensed %s.', bkey);
            end
            if isfield(s, Bkey)
                v = s.(Bkey); assert(isnumeric(v) && isreal(v) && isequal(size(v), [rows, n]) && all(isfinite(v(:))), ...
                    'BMPC:ConstraintDimension', 'Invalid condensed %s.', Bkey);
            end
        end
    end
    if isfield(c, 'terminalSeed') && ~isempty(c.terminalSeed)
        seed = c.terminalSeed;
        assert(isstruct(seed) && isscalar(seed) && all(isfield(seed, {'A', 'b'})), ...
            'BMPC:ConstraintDimension', 'terminalSeed requires A and b.');
        check_allowed_constraint_fields(seed, {'A', 'b'});
        assert(isnumeric(seed.A) && isreal(seed.A) && ismatrix(seed.A) && size(seed.A, 2) == n && ...
            isnumeric(seed.b) && isreal(seed.b) && numel(seed.b) == size(seed.A, 1) && ...
            all(isfinite([seed.A(:); seed.b(:)])), ...
            'BMPC:ConstraintDimension', 'Invalid terminalSeed polytope.');
    end
end

function check_allowed_constraint_fields(s, allowed)
    unknown = setdiff(fieldnames(s), allowed);
    assert(isempty(unknown), 'BMPC:ConstraintFields', ...
        'Unsupported constraint field(s): %s.', strjoin(unknown, ', '));
end

function reject_physical_equalities(c)
    % Physical equality constraints are outside the supported problem class.
    groups = {'stage', 'terminal', 'terminalSeed', 'condensed'};
    keys = {{'Ex', 'Eu', 'e'}, {'Aeq', 'Eu', 'beq'}, {'Aeq', 'Eu', 'beq'}, {'AeqU', 'beq0', 'Beqx'}};
    for i = 1:numel(groups)
        group = groups{i};
        fields = keys{i};
        if ~isfield(c, group) || ~isstruct(c.(group))
            continue;
        end
        entries = c.(group);
        for k = 1:numel(entries)
            for j = 1:numel(fields)
                name = fields{j};
                if isfield(entries(k), name) && ~isempty(entries(k).(name))
                    error('BMPC:EqualityUnsupported', ...
                        'Physical equality constraints are outside the inequality-only BMPC scope (%s.%s).', group, name);
                end
            end
        end
    end
end

function check_group_rows(s, xKey, uKey, rhsKey)
    % Matrices and RHS within one stage/terminal group share the row count.
    rows = [];
    for key = {xKey, uKey}
        name = key{1};
        if ~isfield(s, name) || isempty(s.(name))
            continue;
        end
        d = size(s.(name), 1);
        if isempty(rows)
            rows = d;
        else
            assert(rows == d, 'BMPC:ConstraintDimension', 'Mismatched constraint rows.');
        end
    end
    if isempty(rows)
        rows = 0;
    end
    if isfield(s, rhsKey) && ~isempty(s.(rhsKey))
        assert(numel(s.(rhsKey)) == rows, 'BMPC:ConstraintDimension', 'Constraint RHS rows do not match.');
    end
end
