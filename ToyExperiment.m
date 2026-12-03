function results = ToyExperiment()
    %TOYEXPERIMENT Double-integrator study of equivalence, blocking, and stability.
    %   results = ToyExperiment();
    root = setup_BilevelMPC();

    %% Experiment settings
    settings = struct();
    settings.OutputDir = fullfile(root, 'results', 'toy');
    settings.InitialState = [-1; 0];
    settings.SimulationSteps = 40;                 % 10 seconds at dt=0.25 s
    settings.P1Multistarts = 50;
    settings.MBTrainingStates = 50;
    settings.MBGridSize = [21 21];
    settings.BoundaryInitialStates = 32;
    settings.Decrease = struct('Alpha', 0.80);     % Gamma is computed from the certified lower admissible level.
    solverProfiles = BmpcStationaritySolverProfiles();
    settings.Solver = solverProfiles.Solver;
    settings.StabilitySolver = solverProfiles.StabilitySolver;
    % Blocking rank, training region, and near-active bound settings.
    settings.Blocking = struct( ...
        'rankTolerance', 1e-8, 'referenceTolerance', 1e-4, 'dominanceTolerance', 1e-4, 'nearActiveTolerance', 0.2, ...
        'displayMaxRank', 10, 'publicationActiveRank', 3, 'regionPositionRange', [-1 0], ...
        'regionVelocityRange', [0 0.5], 'randomSeed', 11);

    % Plot formatting for the three numerical studies.
    settings.Plot = struct('fontSize', 15, 'legendFontSize', 15, 'annotationFontSize', 15, ...
        'lineWidth', 0.75, 'emphasisLineWidth', 1.0, 'markerSize', 6.0, 'smallMarkerSize', 4.0);

    % Multistart and reporting options for numerical evaluation.
    settings.Comparison = struct('randomSeed', 7, 'initializationScale', 10, 'globalGapTolerance', 1e-6);
    settings.StopPosition = 0;
    settings.StabilityStudy = struct( 'RepresentativeDirection', [-1; 0], 'EquilibriumProbeSteps', 100, ...
        'EquilibriumAverageWindow', 10, 'PlotFloor', 1e-7);

    problem = ToyConfig();

    if ~isfolder(settings.OutputDir)
        mkdir(settings.OutputDir);
    end

    %% 1. Prepare PH, P1, P2, and PC for the same physical problem.
    laws = struct();
    laws.PH = BilevelMPC(problem, 'PH', 'solverOptions', settings.Solver);
    laws.P1 = BilevelMPC(problem, 'P1', 'solverOptions', settings.Solver);
    laws.P2 = BilevelMPC(problem, 'P2', 'solverOptions', settings.Solver);
    laws.PC = BilevelMPC(problem, 'PC', 'solverOptions', settings.Solver);
    P2matrices = laws.P2.diagnostics('core');
    BilevelMPCReportAssumptions('Toy', laws.P2);

    %% 2. Centralized equivalence and P1 initialization sensitivity.
    results = struct();
    fprintf('[Toy] ToyComparison, %d multistarts.\n', settings.P1Multistarts);
    results.comparison = ToyComparison(P2matrices, laws, problem, settings);

    %% 3. Reference move-blocking and a posteriori gap bounds.
    fprintf('[Toy] ToyMoveBlocking, %d training points.\n', settings.MBTrainingStates);
    results.blocking = ToyMoveBlocking(P2matrices, laws, problem, settings);

    %% 4. Lyapunov-decrease control and closed-loop trajectories.
    laws = struct();
    laws.PH = BilevelMPC(problem, 'PH', 'solverOptions', settings.StabilitySolver);
    laws.P2 = BilevelMPC(problem, 'P2', 'solverOptions', settings.StabilitySolver);
    decreaseArgs = {'Alpha', settings.Decrease.Alpha};
    if isfield(settings.Decrease, 'Gamma')
        decreaseArgs(end + 1:end + 2) = {'Gamma', settings.Decrease.Gamma};
    end
    laws.P2h = BilevelMPC(problem, 'P2h', 'solverOptions', settings.StabilitySolver, decreaseArgs{:});
    fprintf('[Toy] ToyStability, %d boundary initial states.\n', settings.BoundaryInitialStates);
    results.stability = ToyStability(settings.BoundaryInitialStates, problem, settings, laws);
    fprintf('[Toy] Plots written to %s\n', settings.OutputDir);
end

