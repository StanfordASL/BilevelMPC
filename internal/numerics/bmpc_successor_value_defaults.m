function opt = bmpc_successor_value_defaults(problem)
    %BMPC_SUCCESSOR_VALUE_DEFAULTS Numerical/offline settings for value certificates.
    % Method selects exact QCQP or ellipsoid construction. Alpha/Gamma belong
    % to public Alpha/Gamma (canonicalized as request.decrease). No
    % preparation setting can change that choice.
    % The explicit value map is built only when hf/hfM is requested.
    opt = struct();
    duration = 20;
    if nargin >= 1 && ~isempty(problem)
        if isfield(problem, 'SampleTime') && isnumeric(problem.SampleTime) && isscalar(problem.SampleTime) && ...
                isfinite(problem.SampleTime) && problem.SampleTime > 0
            duration = max(1, round(20 / problem.SampleTime)) * problem.SampleTime;
        end
    end
    % InitialState is a physical seed owned by successorValue.physicalInitialState.
    % Its absence means [] (use the equilibrium), not a physical zero state.
    opt.Duration = duration; % offline seed duration, rounded to complete samples
    opt.Advanced = struct('TryUnconstrainedAnchor', true, 'EllipsoidMaxIterations', 1500);
    opt.Offline = struct('BuildValueMap', true, 'MaxSeedQPs', 350);
    opt.VerifyTerminal = true;
end
