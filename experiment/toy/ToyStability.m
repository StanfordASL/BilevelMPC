function result = ToyStability(nBoundary, problem, settings, laws)
    %TOYSTABILITY Lyapunov decrease, closed-loop response and boundary tests.

    %% 1. Reuse the prepared P2 certificate and simulate public laws
    core = laws.P2.diagnostics('core');
    theory = laws.P2h.diagnostics('theory');
    stability = theory.Stability; % chosen alpha/gamma/tolerances, not a physical QP field
    d = settings.StabilityStudy.RepresentativeDirection(:);
    W = core.local.certificate.valueMatrix;
    x0 = core.steady.x + sqrt(stability.gamma / (d' * W * d)) * d;
    nSteps = settings.SimulationSteps;
    plotStyle = settings.Plot;
    sims = CascadeSimulator(problem, laws);
    simPH = sims.PH;
    simP2 = sims.P2;
    simStab = sims.P2h;
    PH = stability_rollout(simPH, core, stability, problem, x0, nSteps, 'PH');
    P2 = stability_rollout(simP2, core, stability, problem, x0, nSteps, 'P2');
    P2stab = stability_rollout(simStab, core, stability, problem, x0, nSteps, 'P2h');

    %% 2. Evaluate the unconstrained P2 equilibrium shift
    equilibriumSteps = settings.StabilityStudy.EquilibriumProbeSteps;
    [longTrajectory, ~] = simP2.rollout(x0, equilibriumSteps, struct('RecordLowerValues', false));
    equilibriumWindow = min([settings.StabilityStudy.EquilibriumAverageWindow, ...
        longTrajectory.Steps, size(longTrajectory.X, 2) - 1]);
    xTail = longTrajectory.X(:, longTrajectory.Steps - equilibriumWindow + 2:longTrajectory.Steps + 1);
    xP2eq = mean(xTail, 2);

    [eqP2, ~] = simP2.rollout(core.steady.x, 1, struct('RecordLowerValues', false));
    [eqP2h, ~] = simStab.rollout(core.steady.x, 1, struct('RecordLowerValues', false));

    %% 3. Verify recursive feasibility on the 32 boundary states
    Hlevel = 0.5 * (core.local.certificate.valueMatrix + core.local.certificate.valueMatrix');
    [VH, DH] = eig(Hlevel);
    dh = real(diag(DH));
    HinvHalf = VH * diag(1 ./ sqrt(dh)) * VH';

    boundaryRuns = cell(1, nBoundary);
    boundarySummary = struct('maxPostLevelRatio', NaN, ...
        'maxPositiveGalpha', NaN, 'maxContractionRatio', NaN, ...
        'maxCascadeError', NaN, 'maxConstraintViolation', NaN, ...
        'allRecursivelyFeasible', true);
    if nBoundary > 0
        angles = 2 * pi * (0:nBoundary - 1) / nBoundary;
        values = NaN(5, nBoundary);
        feasible = false(1, nBoundary);
        for j = 1:nBoundary
            direction = [cos(angles(j)); sin(angles(j))];
            xBoundary = core.steady.x + sqrt(stability.gamma) * HinvHalf * direction;
            r = stability_rollout(simStab, core, stability, problem, xBoundary, nSteps, 'P2h');
            boundaryRuns{j} = struct('X', r.X, 'numSteps', r.numSteps, 'UactByStep', {r.UactByStep});
            values(:, j) = [r.maxPostLevelRatio; r.maxPositiveGalpha; ...
                r.maxContractionRatio; r.maxCascadeError; r.maxConstraintViolation];
            feasible(j) = r.recursiveFeasible;
        end
        boundarySummary.maxPostLevelRatio = finite_max(values(1, :));
        boundarySummary.maxPositiveGalpha = finite_max(values(2, :));
        boundarySummary.maxContractionRatio = finite_max(values(3, :));
        boundarySummary.maxCascadeError = finite_max(values(4, :));
        boundarySummary.maxConstraintViolation = finite_max(values(5, :));
        boundarySummary.allRecursivelyFeasible = all(feasible);
    end

    %% 4. Collect stage costs and print stability diagnostics
    tailWindow = core.dimensions.N;
    [stageH, meanTraceH, meanStageH, tailMeanH] = stage_cost_data(PH, tailWindow);
    [stage2, meanTrace2, meanStage2, tailMean2] = stage_cost_data(P2, tailWindow);
    [stageS, meanTraceS, meanStageS, tailMeanS] = stage_cost_data(P2stab, tailWindow);

    % Numerical summary
    names = {'P_H'; 'P_2'; 'P_2_h'};
    runs = {PH; P2; P2stab};
    maxPostLevelRatio = cellfun(@(r) r.maxPostLevelRatio, runs);
    maxPositiveGalpha = cellfun(@(r) r.maxPositiveGalpha, runs);
    recursiveFeasible = cellfun(@(r) r.recursiveFeasible, runs);
    maxConstraintViolation = cellfun(@(r) r.maxConstraintViolation, runs);
    finalStateError = cellfun(@(r) r.finalStateError, runs);
    Jcl = cellfun(@(r) r.JUcl, runs);
    quadraticCost = cellfun(@(r) sum(r.QuadraticStageCost), runs);
    progressReward = cellfun(@(r) sum(r.ProgressReward), runs);
    meanStageCost = [meanStageH; meanStage2; meanStageS];
    tailMeanStageCost = [tailMeanH; tailMean2; tailMeanS];
    medianSolveTimeMs = 1e3 * cellfun(@(r) r.medianSolveTime, runs);
    p95SolveTimeMs = 1e3 * cellfun(@(r) r.p95SolveTime, runs);
    maxCascadeError = cellfun(@(r) r.maxCascadeError, runs);

    summaryTable = table(maxPostLevelRatio, maxPositiveGalpha, ...
        recursiveFeasible, maxConstraintViolation, finalStateError, Jcl, ...
        meanStageCost, tailMeanStageCost, quadraticCost, progressReward, ...
        medianSolveTimeMs, p95SolveTimeMs, maxCascadeError, 'RowNames', names);
    disp(summaryTable);

    if nBoundary > 0
        fprintf('[Boundary test: %d initial states]\n', nBoundary);
        fprintf('* max post-initial V_L/gamma = %.6e\n', boundarySummary.maxPostLevelRatio);
        fprintf('* max positive G_alpha       = %.6e\n', boundarySummary.maxPositiveGalpha);
        fprintf('* max V_L(x+)/V_L(x)         = %.6e\n', boundarySummary.maxContractionRatio);
        fprintf('* max cascade mismatch       = %.6e\n', boundarySummary.maxCascadeError);
        fprintf('* max ordinary violation     = %.6e\n', boundarySummary.maxConstraintViolation);
        fprintf('* all recursively feasible   = %d\n', boundarySummary.allRecursivelyFeasible);
    end

    %% 5. Compute the displayed Lyapunov trajectories and certified set
    plotFloor = settings.StabilityStudy.PlotFloor;
    vHraw = PH.VL(1:PH.numSteps + 1) / PH.VL(1);
    v2raw = P2.VL(1:P2.numSteps + 1) / P2.VL(1);
    vSraw = P2stab.VL(1:P2stab.numSteps + 1) / P2stab.VL(1);
    kgrid = 0:P2stab.numSteps;
    alphaEnvelopeRaw = stability.alpha .^ kgrid;
    theta = linspace(0, 2 * pi, 400);
    ellipse = core.steady.x + sqrt(stability.gamma) * HinvHalf * [cos(theta); sin(theta)];

    %% 6. Assemble the experiment result once (also used by figure postprocessing)
    result = struct;
    result.representativeInitialState = x0;
    result.PH = PH;
    result.P2 = P2;
    result.P2stab = P2stab;
    result.P2equilibriumEstimate = xP2eq;
    result.equilibriumInputP2 = eqP2.U(:, 1);
    result.equilibriumInputP2stab = eqP2h.U(:, 1);
    result.boundaryRuns = boundaryRuns;
    result.boundarySummary = boundarySummary;
    result.normalizedLyapunov = struct('PH', vHraw, 'P2', v2raw, ...
        'P2stab', vSraw, 'alphaEnvelope', alphaEnvelopeRaw, 'plotFloor', plotFloor);

    %% 7. Postprocess the already computed physical trajectories into Fig. 6
    result.figure = bmpc_plot_paper_toy_stability(result, core, stability, ellipse, plotStyle, settings.OutputDir);

    %% 8. Export paper tables and trajectories
    writetable(summaryTable, fullfile(settings.OutputDir, 'stability_summary.csv'), 'WriteRowNames', true);

    nState = max([PH.numSteps, P2.numSteps, P2stab.numSteps]) + 1;
    timeState = (0:nState - 1)' * core.sampleTime;
    positionTable = table(timeState, ...
        pad_column(PH.X(1, 1:PH.numSteps + 1), nState), ...
        pad_column(P2.X(1, 1:P2.numSteps + 1), nState), ...
        pad_column(P2stab.X(1, 1:P2stab.numSteps + 1), nState), ...
        'VariableNames', {'Time', 'p_PH', 'p_P2', 'p_P2h'});
    writetable(positionTable, fullfile(settings.OutputDir, 'stability_position.csv'));

    nStage = max([PH.numSteps, P2.numSteps, P2stab.numSteps]);
    timeStage = (0:nStage - 1)' * core.sampleTime;
    stageCostTable = table(timeStage, ...
        pad_column(stageH, nStage), pad_column(stage2, nStage), ...
        pad_column(stageS, nStage), pad_column(meanTraceH, nStage), ...
        pad_column(meanTrace2, nStage), pad_column(meanTraceS, nStage), ...
        'VariableNames', {'Time', 'Stage_PH', 'Stage_P2', 'Stage_P2h', ...
        'RunningMean_PH', 'RunningMean_P2', 'RunningMean_P2h'});
    writetable(stageCostTable, fullfile(settings.OutputDir, 'stability_stage_cost.csv'));

end

function run = stability_rollout(sim, core, stability, problem, x0, steps, method)

    [trajectory, diagnostics] = sim.rollout(x0, steps, struct('RecordLowerValues', false));
    X = trajectory.X;
    U = trajectory.U;
    nk = trajectory.Steps;
    W = 0.5 * (core.local.certificate.valueMatrix + core.local.certificate.valueMatrix');
    e = X - core.steady.x;
    VL = sum(e .* (W * e), 1);
    Galpha = VL(2:end) - stability.alpha * VL(1:end - 1);

    quadraticCost = zeros(1, nk);
    stageCost = diagnostics.StageCost; % Public physical economic cost, already computed by the law.
    stageSpec = problem.upper.cost;
    xt = zeros(core.dimensions.n, 1);
    ut = zeros(core.dimensions.m, 1);
    if isfield(stageSpec, 'referenceState')
        xt = stageSpec.referenceState(:);
    end
    if isfield(stageSpec, 'referenceInput')
        ut = stageSpec.referenceInput(:);
    end
    [progressWeight, progressDirection] = ToyPaperProgress(core.upper.stageLinear);
    progressReward = zeros(1, nk);
    cascadeError = nan(1, nk);
    maxConstraintViolation = 0;
    UactByStep = cell(1, nk);
    for k = 1:nk
        xk = X(:, k);
        uk = U(:, k);
        quadraticCost(k) = 0.5 * (xk - xt)' * stageSpec.Q * (xk - xt) + ...
            0.5 * (uk - ut)' * stageSpec.R * (uk - ut);
        increment = X(:, k + 1) - xk;
        progressReward(k) = progressWeight * (progressDirection' * increment);
        record = diagnostics.Records{k};
        UactByStep{k} = record.U;
        % Exact condensed upper/lower inequalities from the shared BilevelMPC derivation.
        GU = core.upper.A * record.U - core.upper.b0 - core.upper.Bx * xk;
        GL = core.lower.A * record.U - core.lower.b0 - core.lower.Bx * xk;
        maxConstraintViolation = max([maxConstraintViolation; GU; GL]);
        cascadeError(k) = record.cascadeError;
    end
    % The steady-state quadratic cost is zero in the published Toy example.
    qinf = 0.5 * (core.steady.x - xt)' * stageSpec.Q * (core.steady.x - xt) + ...
        0.5 * (core.steady.u - ut)' * stageSpec.R * (core.steady.u - ut);
    quadraticCost = quadraticCost - qinf;

    run = struct();
    run.X = X;
    run.U = U;
    run.T = trajectory.T;
    run.numSteps = nk;
    run.VL = VL;
    run.StageCost = stageCost;
    run.QuadraticStageCost = quadraticCost;
    run.ProgressReward = progressReward;
    run.JUcl = sum(stageCost);
    run.UactByStep = UactByStep;
    run.maxConstraintViolation = maxConstraintViolation;
    run.finalStateError = norm(X(:, end) - core.steady.x);
    run.maxPostLevelRatio = max(VL(2:end)) / stability.gamma;
    run.maxPositiveGalpha = max(0, max(Galpha));
    positive = VL(1:end - 1) > max(1e-12, 1e-8 * stability.gamma);
    if any(positive)
        ratios = VL(2:end) ./ VL(1:end - 1);
        run.maxContractionRatio = max(ratios(positive));
    else
        run.maxContractionRatio = NaN;
    end
    c = cascadeError(isfinite(cascadeError));
    if isempty(c)
        run.maxCascadeError = NaN;
    else
        run.maxCascadeError = max(c);
    end
    run.recursiveFeasible = run.maxConstraintViolation <= stability.tol;
    if strcmp(method, 'P2h')
        run.recursiveFeasible = run.recursiveFeasible && run.maxPositiveGalpha <= stability.tol;
    end
    timing = diagnostics.FeedbackTimingMs / 1000;
    run.medianSolveTime = median(timing);
    run.p95SolveTime = percentile95(timing);
end

function [weight, direction] = ToyPaperProgress(stageLinear)
    %TOYPAPERPROGRESS Extract the telescoping progress reward from stage cost.
    % For a*x_k+b*u_k+c*x_(k+1), progress requires a=-c and b=0.
    lin = stageLinear;
    weight = NaN;
    direction = nan(size(lin.xNext));
    scale = max(1, norm([lin.x; lin.u; lin.xNext], inf));
    if norm(lin.x + lin.xNext, inf) <= 1e-12 * scale && ...
            norm(lin.u, inf) <= 1e-12 * scale
        weight = norm(lin.xNext);
        direction = zeros(size(lin.xNext));
        if weight > 0
            direction = -lin.xNext / weight;
        end
    end
end

function p = percentile95(x)
    x = sort(x(isfinite(x)));
    if isempty(x)
        p = NaN;
    else
        p = x(max(1, ceil(.95 * numel(x))));
    end
end

function [stage, runningMean, meanValue, tailMean] = stage_cost_data(run, tailWindow)
    stage = run.StageCost(1:run.numSteps);
    runningMean = cumsum(stage) ./ (1:numel(stage));
    meanValue = runningMean(end);
    nTail = min(max(1, round(tailWindow)), numel(stage));
    tailMean = mean(stage(end - nTail + 1:end));
end

function value = finite_max(values)
    values = values(isfinite(values));
    if isempty(values)
        value = NaN;
    else
        value = max(values);
    end
end

function column = pad_column(values, nRows)
    values = values(:);
    column = NaN(nRows, 1);
    n = min(nRows, numel(values));
    column(1:n) = values(1:n);
end

