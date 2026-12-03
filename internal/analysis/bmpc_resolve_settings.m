function settings = bmpc_resolve_settings(problem, request)
    %BMPC_RESOLVE_SETTINGS Resolve screened options into the method's numerical data.
    % Optional user overrides are merged once; internal consumers use the
    % resulting complete stationarity profile without additional defaults.

    %% A. Select the solver profile and apply screened user overrides.
    settings = struct;
    method = request.methodSpec;
    profiles = BmpcStationaritySolverProfiles();
    solver = profiles.Solver;
    if method.stabilizing
        solver = profiles.StabilitySolver;
    end
    if isfield(request, 'solverOptions')
        % Unspecified tolerances retain their default values.
        user = request.solverOptions;
        for key = fieldnames(user).'
            name = key{1};
            solver.(name) = user.(name);
        end
    end
    settings.stationaritySolverOptions = solver;

    %% B. Reference basis M and decrease parameters alpha, gamma.
    M = eye(double(problem.N) * size(problem.model.B, 2));
    if method.blocked
        M = request.M;
    end
    settings.blockingMatrix = M;

    alpha = 0.95;
    gamma = 0.02;
    gammaSource = 'nominal-evaluation-only';
    autoGammaRequested = false;
    if strcmp(char(problem.lower.terminalDesign.method), 'dare-given-polytope')
        alpha = 0.80;
        gamma = NaN;
    end
    if method.stabilizing
        % A numeric Gamma sets the level directly.
        % 'auto' asks local-proof preparation to compute Gamma;
        % a missing proof is an error, never an assumed certificate.
        dec = request.decrease;
        alpha = dec.Alpha;
        if strcmp(char(problem.lower.terminalDesign.method), 'dare-given-polytope')
            gammaSource = 'local-lqr-default';
        else
            gammaSource = 'invariant-legacy-default';
        end
        if isfield(dec, 'Gamma')
            if ischar(dec.Gamma) || isstring(dec.Gamma)
                autoGammaRequested = true;
                gamma = NaN;
                gammaSource = 'local-lqr-auto';
            else
                gamma = dec.Gamma;
                gammaSource = 'user-specified';
            end
        end
    end
    settings.requestedAlpha = alpha;
    settings.requestedGamma = gamma;
    settings.autoGammaRequested = autoGammaRequested;
    settings.gammaSource = gammaSource;

    %% C. Prepare complete nominal and successor-value solver options.
    if method.exact
        settings.qcqpOptions = resolve_qcqp_options(request);
    end
    if method.stabilizing
        dt = NaN;
        if isfield(problem, 'SampleTime')
            dt = problem.SampleTime;
        end
        settings.successorValue = resolve_successor_settings(problem, request, method.feasible, dt, alpha);
    end
end

function options = resolve_qcqp_options(request)
    % Exact joint-QCQP solver tolerances: numerical policy, not constraints.
    options = struct('ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-10, ...
        'StepTolerance', 1e-12, 'MaxIterations', 300, 'MaxFunctionEvaluations', 3000, ...
        'Display', 'none', 'KKTTolerance', 1e-7);
    if ~isfield(request, 'qcqpOptions')
        return;
    end
    user = request.qcqpOptions;
    for key = fieldnames(user).'
        name = key{1};
        value = user.(name);
        if strcmp(name, 'Display')
            value = char(value);
        else
            value = double(value);
        end
        options.(name) = value;
    end
end

function spec = resolve_successor_settings(problem, request, feasible, dt, alpha)
    % Successor-value solver preparation; physical InitialState is shifted later.
    opt = bmpc_successor_value_defaults(problem);
    physicalInitialState = [];
    if isfield(request, 'preparation')
        prep = request.preparation;
        for key = fieldnames(prep).'
            name = key{1};
            value = prep.(name);
            switch name
                case 'InitialState'
                    % A physical seed, not a numerical option or zero default.
                    physicalInitialState = value(:);
                case 'Advanced'
                    % Only these two named groups permit partial nested overrides.
                    for nested = fieldnames(value).'
                        field = nested{1};
                        opt.Advanced.(field) = value.(field);
                    end
                case 'Offline'
                    for nested = fieldnames(value).'
                        field = nested{1};
                        opt.Offline.(field) = value.(field);
                    end
                otherwise
                    opt.(name) = value;
            end
        end
    end
    validate_effective_successor_settings(opt, feasible, dt);
    o = successor_solver_options(opt, feasible, alpha);
    steps = 0;
    maxSeedQPs = 0;
    if o.ExplicitLowerValue
        steps = round(opt.Duration / dt);
        maxSeedQPs = opt.Offline.MaxSeedQPs;
    end
    spec = struct('numericalOptions', o, 'physicalInitialState', physicalInitialState, ...
        'verifyTerminal', logical(opt.VerifyTerminal), ...
        'offline', struct('steps', steps, 'maxSeedQPs', maxSeedQPs));
end

function o = successor_solver_options(opt, feasible, alpha)
    % These options control numerical tolerances, not the MPC formulation.
    a = opt.Advanced;
    o = bmpc_solver_options(struct('Alpha', alpha, 'AnchorMethod', 'ellipsoid', ...
        'TryUnconstrainedAnchor', a.TryUnconstrainedAnchor, ...
        'EllipsoidMaxIterations', a.EllipsoidMaxIterations, 'FastTracking', true, ...
        'ExplicitLowerValue', logical(opt.Offline.BuildValueMap) && feasible));
    for key = {'TryUnconstrainedAnchor'}
        o.(key{1}) = logical(o.(key{1}));
    end
end

function validate_effective_successor_settings(opt, feasible, dt)
    % Validate the offline HF value-map requirements; native backend is fixed.
    buildMap = opt.Offline.BuildValueMap;
    if feasible && logical(buildMap)
        assert(isfinite(dt) && dt > 0, 'BMPC:WitnessDuration', 'hf map construction requires a positive SampleTime.');
        validateattributes(opt.Duration, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
        assert(abs(round(opt.Duration / dt) * dt - opt.Duration) <= 1e-9, 'BMPC:WitnessDuration', ...
            'Offline seed duration must be a multiple of SampleTime.');
        validateattributes(opt.Offline.MaxSeedQPs, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'nonnegative'});
    elseif feasible
        error('BMPC:Ellipsoid:MapRequired', ...
            'P2hf/P2hfM require Offline.BuildValueMap=true. Use P2h/P2hM for exact QCQP without a map.');
    end
end
