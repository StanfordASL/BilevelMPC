function final = QuadrotorExperiment(action)
    %QUADROTOREXPERIMENT Quadrotor reference-blocking and closed-loop study.
    %   final = QuadrotorExperiment();
    %   final = QuadrotorExperiment('regenerate-m'); % trusted, recompute blocking basis
    % Compare PH, P2, blocked P2, and stability-preserving blocked P2.
    root = setup_BilevelMPC();

    %% Experiment settings
    settings = struct();
    settings.ExampleKind = 'quadrotor';
    settings.InitialState = zeros(12, 1);
    settings.InitialState([4 6 10]) = [-0.30; -1.50; 0.80];
    settings.Duration = 20;                         % seconds; 200 feedback steps
    % The saved blocking-design signature includes all MB settings except LoadFile.
    settings.MB = struct( ...
        'Kind', 'selected_normals', ...            % reference blocking for the paper
        'OnlineRank', 20, ...                     % 4 steady + 16 active normals
        'DesignRank', 20, ...                     % highest rank in greedy search
        'UniformBlocks', 5, ...
        'ExplicitM', [], ...
        'SelectionMethod', 'feasible-first-mean-delta', ...
        'TrainingSeconds', 5, ...
        'Sampling', struct( ...                  % inclusive time windows [s]
                    'P2', struct('Window', [0 5], 'Count', 10), ...
                    'PH', struct('Window', [2 5], 'Count', 10)), ...
        'StudyRanks', [4 8 12 16 20]);
    settings.MB.LoadFile = fullfile(root, 'data', 'quadrotor_mb_cache.mat');  % Set to '' for fresh greedy design
    settings.Decrease = struct('Alpha', 0.95, 'Gamma', 0.02);
    settings.Experiment = struct('Trials', 11, 'WarmupTrials', 1, ...
        'Steps', [], 'RolloutOptions', struct(), 'Visible', 'on');
    settings.OutputDir = fullfile(root, 'results', 'quadrotor');
    settings.Verbose = true;
    settings.StationaritySolverOptions = BmpcStationaritySolverProfiles().StabilitySolver;

    % HF uses the preparation-verified explicit map/reference identities and
    % compiled first-hit, physical rollout, and ellipsoid anchor kernels.
    settings.Preparation = struct('InitialState', settings.InitialState, 'Duration', settings.Duration);

    problem = QuadrotorConfig();
    opt = settings.Experiment;

    %% OPTIONAL ACTIONS
    if nargin > 0
        switch lower(char(action))
            case 'regenerate-m'
                settings.MB.LoadFile = '';
            otherwise
                error('QuadrotorExperiment:Action', 'Only regenerate-m is supported.');
        end
    end
    if ~isfolder(settings.OutputDir)
        mkdir(settings.OutputDir);
    end

    %% A. Prepare PH and P2 for offline move-blocking design.
    PH = BilevelMPC(problem, 'PH');
    P2 = BilevelMPC(problem, 'P2');
    P2matrices = P2.diagnostics('core');

    %% B. Simulate PH and P2 to collect design trajectories.
    x0 = settings.InitialState;
    dt = problem.SampleTime;
    steps = round(settings.MB.TrainingSeconds / dt);
    PHsim = CascadeSimulator(problem, PH);
    P2sim = CascadeSimulator(problem, P2);
    PHresult = PHsim.rollout( x0, steps);
    P2result = P2sim.rollout( x0, steps);

    %% C. Sample trajectories and obtain the condensed reference model.
    samples = sample_trajectory_groups( struct('P2', P2result.X, 'PH', PHresult.X), dt, settings.MB.Sampling);

    %% D. Select M from a verified design or greedy active-set search.
    [fullRows, origin] = BilevelMPCMBResolveDesign( ...
        P2, problem, settings.MB, settings.InitialState, samples, settings.OutputDir, settings.Verbose);
    [M, selectedRows] = online_blocking_matrix(P2matrices, settings.MB, fullRows);

    %% E. Prepare PH, P2, P2M, and P2hfM for timed closed-loop trials.
    laws = struct();
    laws.PH    = BilevelMPC(problem, 'PH', 'solverOptions', settings.StationaritySolverOptions);
    laws.P2    = BilevelMPC(problem, 'P2', 'solverOptions', settings.StationaritySolverOptions);
    laws.P2M   = BilevelMPC(problem, 'P2M', 'M', M, 'solverOptions', settings.StationaritySolverOptions);
    laws.P2hfM = BilevelMPC(problem, 'P2hfM', 'M', M, 'Alpha', settings.Decrease.Alpha, 'Gamma', settings.Decrease.Gamma, ...
                            'preparation', settings.Preparation, 'solverOptions', settings.StationaritySolverOptions);
    BilevelMPCReportAssumptions('Quadrotor', laws.P2hfM);

    % Local lower-value certificate: V_L(x)=x'*P*x/2 near the equilibrium, valid on V_L(x)<=Gamma (x'*P*x<=rho=2*Gamma).
    paperCertificate = laws.P2hfM.successorValueCertificate();

    % Simulate the four policies with the same plant and initial state.
    paperSims = CascadeSimulator(problem, laws);

    %% F. Compare blocking ranks and degradation bounds.
    [paperTable, details] = QuadrotorMBStudy(P2matrices, fullRows, ...
        char(settings.OutputDir), opt.Visible, settings.MB.StudyRanks, P2, samples);
    blockingStudy = struct('paperTable', paperTable, 'details', details);

    %% G. Run the four closed-loop policies with the same trial schedule.
    final = BilevelMPCTrials(problem, paperSims, settings);
    final.blocking = blockingStudy;
    final.mbDesign = paper_blocking_evidence(origin, selectedRows, fullRows, M, P2matrices, samples);

    %% H. Summarize trajectory, cost, and constraint outcomes.
    final = QuadrotorComparison(final, problem, settings, paperCertificate);

    %% I. Report feedback computation times and trial-wise maxima.
    writetable(final.summary, fullfile(settings.OutputDir, 'quadrotor_common_timing_summary.csv'));
    fprintf('[QuadrotorTiming] %d trials, %d warm-up, %d samples/method; feedback clock.\n', ...
        opt.Trials, opt.WarmupTrials, final.summary.UsedTrials(1) * final.steps);
    disp(final.summary);

    %% J. Save results
    save_paper_results(final, settings.OutputDir);

end

function samples = sample_trajectory_groups(trajectories, dt, spec)
    % Sample P2 and PH training trajectories at uniform time intervals.
    samples = struct('X', [], 'times', [], 'groups', strings(1, 0));

    for name = {'P2', 'PH'}
        key = name{1};
        X = trajectories.(key);
        window = spec.(key).Window;
        count = spec.(key).Count;

        idx = 1 + round(linspace(window(1), window(2), count) / dt);
        assert(all(idx >= 1 & idx <= size(X, 2)) && numel(unique(idx)) == count, 'QuadrotorExperiment:Sampling', 'Invalid sample indices.');

        times = (idx - 1) * dt;
        samples.(key) = X(:, idx);
        samples.X = [samples.X, X(:, idx)];
        samples.times = [samples.times, times];
        samples.groups = [samples.groups, repmat(string(key), 1, count)];
    end
end


function evidence = paper_blocking_evidence(origin, selectedRows, fullRows, M, core, samples)
    % Store the selected rows and state samples for paper reporting.
    evidence = struct('origin', origin, ...
        'selectedRows', selectedRows, 'fullGreedyRows', fullRows, ...
        'M', M, 'sampleStates', samples.X, ...
        'steadyBasis', [core.steady.Zx; core.steady.Zu]);
end

function save_paper_results(final, outputDir)
    % Serialize the finalized report only after all four laws and studies finish.
    out = char(outputDir);
    result = final;
    save(fullfile(out, 'quadrotor_common_experiment.mat'), 'result', '-v7');
    writetable(final.summary, fullfile(out, 'quadrotor_common_summary.csv'));
end

function [M, selectedRows] = online_blocking_matrix(core, mb, rows)
    % The quadrotor paper uses only selected-normal reference blocking.
    r = mb.OnlineRank;
    validateattributes(r, {'numeric'}, ...
        {'scalar', 'integer', '>=', core.dimensions.m, '<=', core.dimensions.m + numel(rows)});
    selectedRows = rows(1:r - core.dimensions.m);
    M = BmpcReferenceBlocking(core, 'selected_normals', struct('Rows', selectedRows));
end
