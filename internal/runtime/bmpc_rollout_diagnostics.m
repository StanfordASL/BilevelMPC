function diagnostics = bmpc_rollout_diagnostics(trajectory, rawRecords, timingMs, problem, settings, options)
    %BMPC_ROLLOUT_DIAGNOSTICS Summarize a completed physical trajectory.
    % No controller feedback, simulator propagation, or tic/toc is performed.
    % The simulator supplies one normalized metadata contract for the value
    % evaluator, equilibrium and certificate parameters. Physical constraint
    % reporting still uses the original independent problem specification.
    X = trajectory.X;
    completed = trajectory.Steps;
    attempted = trajectory.Attempted;
    T = trajectory.T;
    solverDefaults = bmpc_solver_options();
    capRelativeTolerance = solverDefaults.CapRelativeTolerance;
    capAbsoluteTolerance = solverDefaults.CapAbsoluteTolerance;

    % Check only the physical first-stage upper inequalities at each
    % receding-horizon step. The public schema permits Cx-only, Cu-only,
    % mixed, pre-state, next-state and step-selected rows. This reporting
    % check is independent of the predicted full-horizon QP residual.
    upperStages = [];
    if isfield(problem, 'upper') && isfield(problem.upper, 'constraints') && ...
            isfield(problem.upper.constraints, 'stage')
        upperStages = problem.upper.constraints.stage;
    end
    V = nan(1, completed + 1);
    StageCost = nan(1, completed);
    UpperViolation = nan(1, completed);
    LowerViolation = nan(1, completed);
    Certified = false(1, completed);
    Bypass = false(1, completed);
    TrackingMode = repmat({''}, 1, completed);
    EndpointMismatch = nan(1, completed);
    Records = cell(attempted, 1);
    for k = 1:attempted
        rec = rawRecords{k}; % Retain the actual public cascade Result.
        if k <= completed
            UpperViolation(k) = 0;
            for j = 1:numel(upperStages)
                s = upperStages(j);
                if isfield(s, 'steps') && ~any(s.steps(:) == 1)
                    continue;
                end
                stageState = X(:, k + 1);
                if isfield(s, 'stateTime') && strcmp(char(s.stateTime), 'pre')
                    stageState = X(:, k);
                end
                Cx = zeros(0, size(X, 1));
                Cu = zeros(0, size(trajectory.U, 1));
                if isfield(s, 'Cx') && ~isempty(s.Cx)
                    Cx = double(s.Cx);
                end
                if isfield(s, 'Cu') && ~isempty(s.Cu)
                    Cu = double(s.Cu);
                end
                rows = max(size(Cx, 1), size(Cu, 1));
                if isempty(Cx)
                    Cx = zeros(rows, numel(stageState));
                end
                if isempty(Cu)
                    Cu = zeros(rows, size(trajectory.U, 1));
                end
                rhs = zeros(rows, 1);
                if isfield(s, 'c') && ~isempty(s.c)
                    rhs = double(s.c(:));
                end
                UpperViolation(k) = max([UpperViolation(k); Cx * stageState+Cu * trajectory.U(:, k)-rhs]);
            end
            % Interpret public cascade metadata independently of physical propagation.
            metrics = read_feedback_metrics(rec, X(:, k + 1));
            StageCost(k) = metrics.stageCost;
            LowerViolation(k) = metrics.lowerViolation;
            V(k) = metrics.lowerValue;
            Certified(k) = metrics.certified;
            Bypass(k) = metrics.bypass;
            TrackingMode{k} = metrics.trackingMode;
            EndpointMismatch(k) = metrics.endpointMismatch;
        end
        Records{k} = rec;
    end
    % Lower values (or accepted upper bounds) are computed ONLY when the
    % caller requests this second output, always outside the feedback clock.
    if logical(options.RecordLowerValues) && ...
            isa(settings.valueAtState, 'function_handle')
        for k = 1:completed + 1
            if ~isfinite(V(k))
                value = settings.valueAtState(X(:, k));
                if isstruct(value)
                    if isfield(value, 'accepted') && value.accepted && ...
                            isfield(value, 'upper') && isfinite(value.upper)
                        V(k) = value.upper;
                    end
                else
                    V(k) = value;
                end
            end
        end
    end
    entry = NaN;
    if isfinite(settings.gamma)
        j = find(V <= settings.gamma, 1);
        if ~isempty(j)
            entry = T(j);
        end
    end
    decayViolations = NaN;
    if numel(V) >= 2 && all(isfinite(V)) && isfinite(settings.alpha)
        decayViolations = sum(V(2:end) > settings.alpha * V(1:end - 1) + ...
            capRelativeTolerance * V(1:end - 1) + capAbsoluteTolerance);
    end
    LyapunovDecrease = nan(1, completed);
    if numel(V) >= 2 && isfinite(settings.alpha)
        LyapunovDecrease = V(2:end) - settings.alpha * V(1:end - 1);
    end
    if ~logical(options.KeepRaw)
        for k = 1:numel(Records)
            if isstruct(Records{k}) && isfield(Records{k}, 'evidence')
                Records{k}.evidence = [];
            end
        end
    end
    if isempty(timingMs)
        medianMs = NaN;
        p95Ms = NaN;
        maxMs = NaN;
    else
        medianMs = median(timingMs);
        t = sort(timingMs);
        pos = 1 + 0.95 * (numel(t) - 1);
        i = floor(pos);
        j = ceil(pos);
        p95Ms = t(i) + (pos - i) * (t(j) - t(i));
        maxMs = max(timingMs);
    end
    finalNorm = norm(X(:, end) - settings.equilibrium(:));
    summary = struct('Jreal', sum(StageCost), ...
        'FinalValue', V(end), 'FinalNorm', finalNorm, ...
        'MaxPositionViolation', max([0, UpperViolation]), ...
        'CertificateEntry_s', entry, 'DecayViolations', decayViolations, ...
        'MedianMs', medianMs, 'P95Ms', p95Ms, 'WorstObservedMs', maxMs, ...
        'P2CertifiedSteps', sum(Certified), ...
        'ReferenceBypassSteps', sum(Bypass));
    % P2Certified counts HF nominal-endpoint reuse, NOT generic safety.
    certification = struct('P2Certified', Certified, ...
        'EndpointMismatch', EndpointMismatch);
    diagnostics = struct('FeedbackTimingMs', timingMs, ...
        'StageCost', StageCost, 'LowerValue', V, 'LowerValueKind', settings.valueKind, ...
        'UpperViolation', UpperViolation, 'LowerViolation', LowerViolation, ...
        'LyapunovDecrease', LyapunovDecrease, 'TrackingMode', {TrackingMode}, ...
        'ReferenceBypass', Bypass, 'Certification', certification, ...
        'Records', {Records}, 'Summary', summary, ...
        'TimingDefinition', ...
        'controller feedback (including applied lower tracking), excluding offline preparation and simulator propagation');
end

function metrics = read_feedback_metrics(rec, xnext)
    % Convert optional public feedback fields to diagnostics values once per step.
    metrics = struct('stageCost', NaN, 'lowerViolation', NaN, 'lowerValue', NaN, ...
        'certified', false, 'bypass', false, ...
        'trackingMode', '', 'endpointMismatch', NaN);
    if ~isstruct(rec)
        return;
    end
    metrics.stageCost = field_or(rec, 'stageCost', NaN);
    metrics.lowerViolation = field_or(rec, 'maxLowerViolation', NaN);
    metrics.lowerValue = field_or(rec, 'currentLowerValue', NaN);
    metrics.certified = logical(field_or(rec, 'p2Certified', false));
    metrics.bypass = logical(field_or(rec, 'referenceBypass', false));
    metrics.trackingMode = field_or(rec, 'trackingMode', '');
    evidence = field_or(rec, 'evidence', []);
    if isstruct(evidence) && isfield(evidence, 'xnext') && ...
            isnumeric(evidence.xnext) && numel(evidence.xnext) == numel(xnext)
        metrics.endpointMismatch = norm(xnext - evidence.xnext(:), inf);
    end
end

function value = field_or(source, name, default)
    if isstruct(source) && isfield(source, name)
        value = source.(name);
    else
        value = default;
    end
end
