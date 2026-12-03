function sims = CascadeSimulator(problem, laws)
    %CASCADESIMULATOR Simulate one MPC law or a collection of named laws.
    %   sim =CascadeSimulator(problem,law);
    %   sims=CascadeSimulator(problem,laws);
    %   trajectory=sim.rollout(x0,steps);
    %   [trajectory,diagnostics]=sim.rollout(x0,steps);
    %
    % A named collection yields simulators such as sims.PH and sims.P2.
    % Each rollout applies law.cascade or law.rolloutFeedback at every step.
    % Calling code releases prepared laws with law.close().

    %% A. Validate the prepared controller collection.
    assert(isstruct(problem) && isscalar(problem) && isfield(problem, 'model') && ...
        isstruct(problem.model) && isfield(problem.model, 'A') && ...
        isfield(problem.model, 'B') && isfield(problem, 'SampleTime'), ...
        'BMPC:SimulatorModel', 'Supply a problem with model.A/B and SampleTime.');
    if ~isstruct(laws) || ~isscalar(laws)
        error('BMPC:CascadeLaws', 'Supply a prepared law or a caller-assembled scalar law collection.');
    end
    if isfield(laws, 'cascade')
        sims = single_simulator(problem, laws);
        return;
    end
    names = fieldnames(laws);
    sims = struct();
    for j = 1:numel(names)
        name = names{j};
        if strcmp(name, 'close') && isa(laws.(name), 'function_handle')
            continue; % Caller owns law-collection lifecycle.
        end
        law = laws.(name);
        if ~isstruct(law) || ~isscalar(law) || ~isfield(law, 'cascade')
            error('BMPC:CascadeLaws', 'Each named entry must be a prepared law with .cascade.');
        end

        sims.(name) = single_simulator(problem, law);
    end
    if isempty(fieldnames(sims))
        error('BMPC:CascadeLaws', 'The law collection has no cascade laws.');
    end
end

function sim = single_simulator(problem, law)
    %SINGLE_SIMULATOR Propagate x_(k+1)=A*x_k+B*u_k under a prepared law.
    %   sim=CascadeSimulator(problem,law);
    %   trajectory=sim.rollout(x0,steps);
    %   [trajectory,diagnostics]=sim.rollout(x0,steps,options);
    %   step=sim.step(x);
    %
    % trajectory contains physical states, inputs, timing, and stop status.
    % A requested second output summarizes feasibility and performance.

    assert(isstruct(law) && isscalar(law) && isfield(law, 'cascade') && ...
        isa(law.cascade, 'function_handle'), ...
        'BMPC:SimulatorLaw', 'Supply exactly one prepared law with .cascade.');

    %% A. Physical plant and controller contract.
    % x_(k+1) = A*x_k + B*u_k; cascade reports the applied input u_k.
    A = problem.model.A;
    B = problem.model.B;
    dt = problem.SampleTime;
    validateattributes(A, {'numeric'}, {'2d', 'real', 'finite'});
    validateattributes(B, {'numeric'}, {'2d', 'real', 'finite'});
    n = size(A, 1);
    m = size(B, 2);
    if n == 0 || m == 0 || size(A, 2) ~= n || size(B, 1) ~= n
        error('BMPC:SimulatorModel', 'A must be square and B must have matching rows.');
    end
    validateattributes(dt, {'numeric'}, {'scalar', 'real', 'positive', 'finite'});

    % Every law is called with the current physical state only.
    feedback = law.cascade;
    % Read available simulation bounds and equilibrium data, if provided.
    simulation = struct('valueAtState', [], 'gamma', NaN, 'alpha', NaN, ...
        'equilibrium', zeros(n, 1), 'valueKind', 'unavailable');
    if isfield(law, 'simulation')
        supplied = law.simulation;
        assert(isstruct(supplied) && isscalar(supplied), ...
            'BMPC:SimulatorDiagnostics', 'law.simulation must be a scalar struct.');
        for name = fieldnames(simulation).'
            if isfield(supplied, name{1})
                simulation.(name{1}) = supplied.(name{1});
            end
        end
    end
    sim = struct('step', @step, 'rollout', @rollout);

    function out = step(x)
        out = physical_step(check_state(x));
    end

    %% B. Repeated physical rollout and requested diagnostics.
    function [trajectory, diagnostics] = rollout(x0, steps, options)
        if nargin < 3 || isempty(options)
            options = struct();
        end
        options = rollout_options(options);
        x0 = check_state(x0);
        validateattributes(steps, {'numeric'}, {'scalar', 'integer', 'nonnegative', 'finite'});
        X = zeros(n, steps + 1);
        X(:, 1) = x0;
        U = zeros(m, steps);
        % Store detailed histories only when diagnostics are requested.
        withDiagnostics = nargout > 1;
        timing = [];
        records = [];
        if withDiagnostics
            timing = nan(1, steps);
            records = cell(steps, 1);
        end
        completed = 0;
        attempted = 0;
        status = 'completed';
        equilibrium = simulation.equilibrium(:);
        for k = 1:steps
            r = physical_step(X(:, k));
            attempted = k;
            if withDiagnostics
                timing(k) = r.timing_ms;
                records{k} = retain_record(r.control, options.KeepRaw);
            end
            if ~r.accepted
                status = r.status;
                break;
            end
            U(:, k) = r.u;
            X(:, k + 1) = r.xnext;
            completed = k;
            if options.StopTolerance > 0 && ...
                    norm(r.xnext - equilibrium) < options.StopTolerance
                status = 'state_tolerance_reached';
                break;
            end
        end
        trajectory = struct('X', X(:, 1:completed + 1), ...
            'U', U(:, 1:completed), 'T', (0:completed) * dt, ...
            'Steps', completed, 'RequestedSteps', steps, ...
            'Attempted', attempted, 'Completed', completed == steps, ...
            'status', status);
        if withDiagnostics
            diagnostics = bmpc_rollout_diagnostics( ...
                trajectory, records(1:attempted), timing(1:attempted), ...
                problem, simulation, options);
        end
    end

    function out = physical_step(x)
        % Interpret controller feedback once, then propagate the physical plant.
        result = normalize_control_feedback(feedback(x), m);
        if ~result.accepted
            out = struct('accepted', false, 'status', result.status, 'u', [], ...
                'xnext', [], 'control', result.raw, ...
                'timing_ms', result.timing_ms, 'timingSource', result.timingSource);
            return;
        end
        u = result.u;
        xnext = A * x + B * u;
        out = struct('accepted', true, 'status', result.status, 'u', u, ...
            'xnext', xnext, 'control', result.raw, ...
            'timing_ms', result.timing_ms, 'timingSource', result.timingSource);
    end

    function x = check_state(x)
        if ~isnumeric(x) || ~isreal(x) || numel(x) ~= n || any(~isfinite(x(:)))
            error('BMPC:SimulatorState', 'Expected a finite n-state vector.');
        end
        x = x(:);
    end
end

function record = normalize_control_feedback(raw, m)
    % Accept a physical input vector or a cascade result with optional metadata.
    % The timing belongs to the controller, not to simulator propagation.
    record = struct('raw', raw, 'u', raw, 'accepted', true, 'status', 'completed', ...
        'timing_ms', NaN, 'timingSource', 'unreported');
    if isstruct(raw)
        if isfield(raw, 'timing_ms')
            record.timing_ms = raw.timing_ms;
            if ~isnumeric(record.timing_ms) || ~isscalar(record.timing_ms) || ...
                    ~isreal(record.timing_ms) || ~isfinite(record.timing_ms) || record.timing_ms < 0
                error('BMPC:SimulatorTiming', 'Invalid controller timing_ms.');
            end
            record.timingSource = 'controller-feedback';
        end
        if ~isfield(raw, 'u')
            error('BMPC:SimulatorLaw', 'Cascade record has no .u field.');
        end
        record.u = raw.u;
        if isfield(raw, 'accepted')
            record.accepted = logical(raw.accepted);
        end
        if isfield(raw, 'status')
            record.status = char(raw.status);
        end
    end
    if ~record.accepted
        return;
    end
    if ~isnumeric(record.u) || ~isreal(record.u) || ...
            numel(record.u) ~= m || any(~isfinite(record.u(:)))
        error('BMPC:SimulatorInput', 'Applied control must be a finite m-vector.');
    end
    record.u = record.u(:);
end

function record = retain_record(control, keepRaw)
    % Record value, constraint, and timing signals for rollout diagnostics.
    record = control;
    if keepRaw || ~isstruct(control)
        return;
    end
    for name = {'U', 'Theta'}
        if isfield(record, name{1})
            record.(name{1}) = [];
        end
    end
    if ~isfield(control, 'evidence') || ~isstruct(control.evidence)
        return;
    end
    source = control.evidence;
    evidence = struct();
    for name = {'xnext', 'p2Certified'}
        if isfield(source, name{1})
            evidence.(name{1}) = source.(name{1});
        end
    end
    record.evidence = evidence;
end

function options = rollout_options(options)
    assert(isstruct(options) && isscalar(options), ...
        'BMPC:RolloutOptions', 'Rollout options must be a scalar struct.');
    allowed = {'KeepRaw', 'RecordLowerValues', 'StopTolerance'};
    assert(all(ismember(fieldnames(options), allowed)), ...
        'BMPC:RolloutOptions', 'Unexpected rollout option.');
    defaults = struct('KeepRaw', true, 'RecordLowerValues', true, ...
        'StopTolerance', 0);
    for field = fieldnames(defaults).'
        if ~isfield(options, field{1})
            options.(field{1}) = defaults.(field{1});
        end
    end
    validateattributes(options.KeepRaw, {'logical', 'numeric'}, {'scalar', 'binary'});
    validateattributes(options.RecordLowerValues, {'logical', 'numeric'}, {'scalar', 'binary'});
    validateattributes(options.StopTolerance, {'numeric'}, ...
        {'scalar', 'real', 'nonnegative', 'finite'});
end
