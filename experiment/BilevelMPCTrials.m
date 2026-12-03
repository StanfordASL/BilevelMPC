function result = BilevelMPCTrials(problem, sims, settings)
    %BILEVELMPCTRIALS Repeated cascade rollouts and paper timing summary.
    %   result=BilevelMPCTrials(problem,paperSims,settings)
    % paperSims is the result of CascadeSimulator(problem,paperLaws).
    % Method/trial scheduling, warmup, aggregation and the paper's
    % paper report field names belong HERE, not in the simulator.
    % This function never prepares a controller, propagates a plant itself,
    % re-times a feedback call, or changes a numerical certification route.

    % CascadeSimulator owns the law/model contract; Trials owns only the schedule.
    if ~isstruct(sims) || ~isscalar(sims)
        error('BMPC:CommonExperiment', 'Expected a CascadeSimulator bundle.');
    end
    methods = fieldnames(sims);
    if isempty(methods)
        error('BMPC:CommonExperiment', 'No cascade simulators.');
    end
    % The Experiment owns the complete trial schedule; there is only one caller.
    % Do not copy four fields into an almost identical options struct.
    opt = settings.Experiment;
    example = 'experiment';
    if isfield(settings, 'ExampleKind')
        example = char(settings.ExampleKind);
    end
    if isempty(opt.Steps)
        assert(isfield(settings, 'Duration'), ...
            'BMPC:CommonExperimentOptions', 'Duration is required if Steps is empty.');
        steps = round(settings.Duration / problem.SampleTime);
        assert(abs(steps * problem.SampleTime - settings.Duration) < 1e-9, ...
            'BMPC:CommonExperimentOptions', 'Duration must align with SampleTime.');
    else
        steps = opt.Steps;
    end
    if opt.Trials > 1 && ~isfield(opt.RolloutOptions, 'KeepRaw')
        opt.RolloutOptions.KeepRaw = false;
    end
    runs = struct();
    rows = struct([]);
    for k = 1:numel(methods)
        method = methods{k};
        % Every simulator already binds one law; Trials only schedules runs.
        sim = sims.(method);
        % The simulator's .rollout is the only method invoked by Trials.
        samples = cell(opt.Trials, 1);
        for j = 1:opt.Trials
            [trajectory, diagnostics] = sim.rollout( ...
                settings.InitialState, steps, opt.RolloutOptions);
            samples{j} = paper_run(trajectory, diagnostics);
            if ~samples{j}.Completed
                error('BMPC:CommonExperimentIncomplete', '%s trial %d stopped: %s (completed %d/%d).', ...
                    method, j, samples{j}.status, samples{j}.Steps, steps);
            end
        end
        runs.(method) = samples;
        used = samples(opt.WarmupTrials + 1:end);
        allTimes = zeros(1, numel(used) * steps);
        maxima = zeros(numel(used), 1);
        for j = 1:numel(used)
            indices = (j - 1) * steps + (1:steps);
            allTimes(indices) = used{j}.TimingMs;
            maxima(j) = used{j}.WorstObservedMs;
        end
        last = samples{end};
        sorted = sort(allTimes);
        pos = 1 + .95 * (numel(sorted) - 1);
        lo = floor(pos);
        hi = ceil(pos);
        pct95 = sorted(lo) + (pos - lo) * (sorted(hi) - sorted(lo));
        row = struct('Method', string(method), 'Trials', opt.Trials, ...
            'UsedTrials', numel(used), 'Steps', last.Steps, ...
            'Completed', last.Completed, 'Jreal', last.Jreal, ...
            'FinalNorm', last.FinalNorm, ...
            'MaxPositionViolation', last.MaxPositionViolation, ...
            'CertificateEntry_s', last.CertificateEntry_s, ...
            'DecayViolations', last.DecayViolations, ...
            'Median_ms', median(allTimes), 'P95_ms', pct95, ...
            'MeanOfTrialMaxima_ms', mean(maxima), ...
            'WorstObserved_ms', max(allTimes), ...
            'ReferenceBypassSteps', last.ReferenceBypassSteps);
        rows = [rows; row]; %#ok<AGROW>
    end
    result = struct('exampleKind', example, ...
        'methods', {methods}, 'runs', runs, 'summary', struct2table(rows), ...
        'steps', steps, 'warmupTrials', opt.WarmupTrials, ...
        'TimingDefinition', ['unified feedback control/physical realization only; ' ...
    'offline preparation and value diagnostics excluded']);
    fprintf('[CommonTrials] %s: %d methods, %d trials, %d steps.\n', ...
        example, numel(methods), opt.Trials, steps);
end

function run = paper_run(trajectory, d)
    % Preserve physical paper outputs at the experiment boundary;
    % the cascade simulator only returns trajectory and requested diagnostics.
    s = d.Summary;
    % Per-step internal records have already contributed to Summary and
    % Certification. They are not paper outputs and must not be stored across
    % all 11 trials; independent users can request simulator diagnostics.
    run = struct('status', trajectory.status, 'Completed', trajectory.Completed, ...
        'Steps', trajectory.Steps, ...
        'X', trajectory.X, 'U', trajectory.U, 'T', trajectory.T, ...
        'StageCost', d.StageCost, 'Jreal', s.Jreal, ...
        'V', d.LowerValue, 'FinalValue', s.FinalValue, ...
        'FinalNorm', s.FinalNorm, ...
        'MaxPositionViolation', s.MaxPositionViolation, ...
        'CertificateEntry_s', s.CertificateEntry_s, ...
        'DecayViolations', s.DecayViolations, ...
        'TimingMs', d.FeedbackTimingMs, 'WorstObservedMs', s.WorstObservedMs, ...
        'ReferenceBypassSteps', s.ReferenceBypassSteps);
end
