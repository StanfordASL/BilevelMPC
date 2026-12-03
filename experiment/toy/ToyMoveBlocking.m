function result = ToyMoveBlocking(core, laws, problem, settings)
    %TOYMOVEBLOCKING Standard/active-set reduced-QP and certificate study.

    nTrain = settings.MBTrainingStates;
    nGrid = settings.MBGridSize;
    blocking = settings.Blocking;
    x0 = settings.InitialState(:);
    boundLaw = laws.P2;
    PHLaw = laws.PH;

    %% 1. Read the canonical P2 core and the paper's blocking parameters
    N = core.dimensions.N;
    rankTol = blocking.rankTolerance;
    refTol = blocking.referenceTolerance;
    domTol = blocking.dominanceTolerance;
    publicationTarget = round(blocking.publicationActiveRank);
    displayMaxRank = min(N, max([1, round(blocking.displayMaxRank), publicationTarget]));

    region = task_region(nGrid, blocking);

    %% 2. Standard P_2^M family and nominal Delta bounds (Theorem 3)
    standardM = cell(1, N);
    standardGap = NaN(1, N);
    exactBound = NaN(1, N);
    nearBound = NaN(1, N);
    full = boundLaw.upper(x0);
    for r = 1:N
        standardM{r} = BmpcReferenceBlocking(core, 'prefix_tail', struct('Rank', r));
        plan = boundLaw.blocked(x0, standardM{r});
        standardGap(r) = plan.f - full.f;
        exactBound(r) = boundLaw.Delta(x0, plan);
        nearBound(r) = boundLaw.Delta_ep( x0, blocking.nearActiveTolerance, plan);
    end
    standardRank = 1:N;

    %% 3. Sample 50 feasible training states and count lower active normals
    [trainStates, activeFrequency] = ...
        sample_training_states(core, region, nTrain, blocking.randomSeed, PHLaw, size(core.lower.A, 1));

    %% 4. Active-set completion of the reference space (Proposition 2)
    [activeM, activeRows, activeRank] = active_family(core, activeFrequency, rankTol);

    %% 5. Active-set P_2^M and a posteriori bounds (Theorem 3)
    activeGap = NaN(size(activeRank));
    activeUB = NaN(size(activeRank));
    activeTB = NaN(size(activeRank));
    for i = 1:numel(activeRank)
        try
            plan = boundLaw.blocked(x0, activeM{i});
            gap = plan.f - full.f;
            bound = boundLaw.Delta(x0, plan);
            nearBoundValue = boundLaw.Delta_ep( x0, blocking.nearActiveTolerance, plan);
        catch ME
            if ~BilevelMPCIsNumericalRejection(ME)
                rethrow(ME);
            end
            continue % An infeasible candidate has no performance gap.
        end
        activeGap(i) = gap;
        activeUB(i) = bound;
        activeTB(i) = nearBoundValue;
    end

    %% 6. Evaluate public reduced QPs on an independent 21x21 grid
    stdKeep = find(standardRank <= displayMaxRank);
    actKeep = find(activeRank <= displayMaxRank);
    evalM = [standardM(stdKeep), activeM(actKeep)];
    grid = ToyGridQP(region.geometricStates, evalM, PHLaw, boundLaw, settings.Solver);

    nStd = numel(stdKeep);
    stdMetrics = metrics_from_grid(grid, 1:nStd, refTol, domTol);
    actMetrics = metrics_from_grid(grid, nStd + (1:numel(actKeep)), refTol, domTol);
    conditionRate = active_condition_rates( grid.activeSets, grid.valid, activeRows(actKeep));

    %% 7. Rank-3 reconstruction region and Proposition 2 map
    publicationRank = publicationTarget;
    mapActiveIndex = nearest_rank(activeRank, publicationRank);
    publicationRank = activeRank(mapActiveIndex);
    Mmap = activeM{mapActiveIndex};
    Imap = activeRows{mapActiveIndex};

    map = task_map(region, Mmap, Imap, refTol, grid);
    sim = CascadeSimulator(problem, PHLaw);
    trajectory = sim.rollout(x0, settings.SimulationSteps);
    map.PH = struct('X', trajectory.X, 'numSteps', trajectory.Steps);

    %% 8. Compare equal-rank standard vs active-set completion
    iStd = find(standardRank(stdKeep) == publicationRank, 1);
    iAct = find(activeRank(actKeep) == publicationRank, 1);
    rankMatched = struct('rank', publicationRank, ...
        'standardCoverage', pick(stdMetrics.reconstruction, iStd), ...
        'activeCoverage', pick(actMetrics.reconstruction, iAct), ...
        'standardP95Gap', pick(stdMetrics.p95Gap, iStd), ...
        'activeP95Gap', pick(actMetrics.p95Gap, iAct), ...
        'activeRows', Imap);

    %% 9. Retain the actual numerical study
    result = struct;
    result.standard = struct('rank', standardRank, 'gap', standardGap, ...
        'bound', exactBound, 'tightBound', nearBound, 'metrics', stdMetrics);
    result.active = struct('rank', activeRank, 'gap', activeGap, ...
        'bound', activeUB, 'tightBound', activeTB, 'metrics', actMetrics);
    result.trainStates = trainStates;
    result.map = map;
    result.rankMatched = rankMatched;

    %% 10. Export the paper figure and grid summary
    result.figure = bmpc_plot_paper_toy_move_blocking(result, core, settings);
    summary = make_summary_table(standardRank(stdKeep), stdMetrics, activeRank(actKeep), actMetrics, conditionRate);
    writetable(summary, fullfile(settings.OutputDir, 'move_blocking_summary.csv'));

    fprintf('[Move blocking] rank %d: reconstruction %.1f/%.1f%%, ', ...
        publicationRank, 100 * rankMatched.standardCoverage, 100 * rankMatched.activeCoverage);
    fprintf('p95 gap %.3g/%.3g (standard/active-set).\n', rankMatched.standardP95Gap, rankMatched.activeP95Gap);

end

%% Training states and reference subspaces
function region = task_region(nGrid, blocking)
    p = blocking.regionPositionRange(:).';
    v = blocking.regionVelocityRange(:).';
    [P, V] = ndgrid(linspace(p(1), p(2), nGrid(1)), ...
        linspace(v(1), v(2), nGrid(2)));
    region.pRange = p;
    region.vRange = v;
    region.geometricStates = [P(:)'; V(:)'];
end

function [states, frequency] = sample_training_states(core, region, nSamples, seed, PHLaw, nRows)
    % Rejection sampling and PH active-row counts; keep the original RNG stream.
    rng(seed);
    states = NaN(core.dimensions.n, nSamples);
    frequency = zeros(nRows, 1);
    count = 0;
    attempts = 0;
    maxAttempts = max(200, 50 * nSamples);
    while count < nSamples && attempts < maxAttempts
        attempts = attempts + 1;
        x = [uniform(region.pRange); uniform(region.vRange)];
        try
            ph = PHLaw.upper(x);
        catch ME
            if ~BilevelMPCIsNumericalRejection(ME)
                rethrow(ME);
            end
            continue;
        end
        if ~ph.accepted || ~ph.upperFeasible
            continue;
        end
        count = count + 1;
        states(:, count) = x;
        activeRows = ph.activeSet(:).';
        frequency(activeRows) = frequency(activeRows) + 1;
    end
    assert(count == nSamples, 'ToyMoveBlocking:Sampling', ...
        'Could not collect the requested number of feasible training states.');
end

function [matrices, indexSets, ranks] = active_family(core, frequency, tol)
    % Original PH frequency ordering with row-index tie breaking.
    M1 = orth(BmpcReferenceBlocking(core, 'prefix_tail', struct('Rank', 1)), tol);
    allRows = (1:size(core.lower.A, 1)).';
    [~, permutation] = sortrows([-frequency(:), allRows], [1 2]);
    rowOrder = allRows(permutation).';
    matrices = {M1};
    indexSets = {zeros(1, 0)};
    ranks = size(M1, 2);
    selected = zeros(1, 0);
    for row = rowOrder
        selected(end + 1) = row; %#ok<AGROW>
        D = core.lower.Ctheta \ core.lower.A(selected, :)';
        M = orth([M1, D], tol);
        if size(M, 2) > ranks(end)
            matrices{end + 1} = M; %#ok<AGROW>
            indexSets{end + 1} = selected; %#ok<AGROW>
            ranks(end + 1) = size(M, 2); %#ok<AGROW>
        else
            indexSets{end} = selected;
        end
        if ranks(end) == core.dimensions.nU
            break;
        end
    end
    if ranks(end) < core.dimensions.nU
        matrices{end + 1} = eye(core.dimensions.nU);
        indexSets{end + 1} = 1:size(core.lower.A, 1);
        ranks(end + 1) = core.dimensions.nU;
    end
end

function metrics = metrics_from_grid(grid, rows, refTol, domTol)
    metrics.reconstruction = NaN(1, numel(rows));
    metrics.dominance = NaN(1, numel(rows));
    metrics.feasible = NaN(1, numel(rows));
    metrics.p95Gap = NaN(1, numel(rows));
    valid = grid.valid;
    for k = 1:numel(rows)
        i = rows(k);
        metrics.reconstruction(k) = mean(grid.projection(i, valid) <= refTol);
        metrics.feasible(k) = mean(grid.feasible(i, valid));
        dom = grid.feasible(i, valid) & grid.dominance(i, valid) <= domTol;
        metrics.dominance(k) = mean(dom);
        idx = valid & grid.feasible(i, :) & isfinite(grid.gap(i, :));
        if any(idx)
            metrics.p95Gap(k) = percentile(max(grid.gap(i, idx), 0), 95);
        end
    end
end

function rate = active_condition_rates(activeSets, valid, indexSets)
    rate = NaN(1, numel(indexSets));
    for i = 1:numel(indexSets)
        mask = false(size(valid));
        for j = find(valid)
            mask(j) = all(ismember(activeSets{j}, indexSets{i}));
        end
        rate(i) = mean(mask(valid));
    end
end

function map = task_map(region, M, I, refTol, grid)
    % Map uses PH availability/compatibility, including points where P2 failed.
    map.states = region.geometricStates;
    map.outsideXHU = grid.phAvailable & ~grid.compatible;
    classified = grid.phAvailable & grid.compatible;
    reconstructed = false(size(classified));
    certified = false(size(classified));
    for j = find(grid.phAvailable)
        theta = grid.phReference(:, j);
        reconstructed(j) = norm(theta - M * (M \ theta), inf) <= refTol;
        certified(j) = all(ismember(grid.activeSets{j}, I));
    end
    map.certifiedAndReconstructed = classified & certified & reconstructed;
    map.reconstructedOnly = classified & reconstructed & ~certified;
    map.notReconstructed = classified & ~reconstructed;
    if any(classified)
        map.coverage = mean(reconstructed(classified));
    else
        map.coverage = NaN;
    end
end

%% Small utilities
function i = nearest_rank(ranks, target)
    i = find(ranks == target, 1);
    if isempty(i)
        [~, i] = min(abs(ranks - target));
    end
end

function x = uniform(range)
    x = range(1) + (range(2) - range(1)) * rand;
end

function q = percentile(x, p)
    x = sort(x(isfinite(x)));
    if isempty(x)
        q = NaN;
        return;
    end
    if isscalar(x)
        q = x;
        return;
    end
    t = 1 + (numel(x) - 1) * p / 100;
    lo = floor(t);
    hi = ceil(t);
    q = (hi - t) * x(lo) + (t - lo) * x(hi);
end

function value = pick(array, index)
    if isempty(index)
        value = NaN;
    else
        value = array(index);
    end
end

function T = make_summary_table(rStd, mStd, rAct, mAct, condition)
    family = [repmat({'standard'}, numel(rStd), 1); ...
              repmat({'active-set'}, numel(rAct), 1)];
    rank = [rStd(:); rAct(:)];
    reconstruction = [mStd.reconstruction(:); mAct.reconstruction(:)];
    dominance = [mStd.dominance(:); mAct.dominance(:)];
    feasible = [mStd.feasible(:); mAct.feasible(:)];
    p95Gap = [mStd.p95Gap(:); mAct.p95Gap(:)];
    propositionCondition = [NaN(numel(rStd), 1); condition(:)];
    T = table(family, rank, reconstruction, dominance, feasible, p95Gap, ...
        propositionCondition, 'VariableNames', ...
        {'Family', 'Rank', 'ReconstructionRate', 'DominanceRate', ...
        'FeasibleRate', 'P95Gap', 'Proposition2ConditionRate'});
end

