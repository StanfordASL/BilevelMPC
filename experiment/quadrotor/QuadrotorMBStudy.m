function [T, d] = QuadrotorMBStudy(core, rows, output, visibility, paperRanks, P2, samples)
    %QUADROTORMBSTUDY Offline Table I: blocked inputs and a posteriori Delta.
    N = double(core.dimensions.N);
    m = double(core.dimensions.m);
    rows = double(rows(:).');
    paperRanks = double(paperRanks(:).');
    XP2 = samples.P2;
    XPH = samples.PH;
    check_study_dimensions(core, XPH, XP2, rows, paperRanks);
    X = [XP2, XPH];
    times = samples.times;
    groups = samples.groups;
    nX = size(X, 2);
    % One full P2 quadratic view provides the reference-space objective.
    % Never reconstruct the upper economic cost coefficients in the Experiment.
    fullQP = P2.reducedQP();

    %% 1. Construct the nested reference subspaces (Proposition 2)
    % Selected active normals: im M_r = im [M_1, C_Theta^{-1} G_{L,I}'].
    % Evaluate each candidate within the P2^M reference subspace.
    activeM = cell(1, numel(rows) + 1);
    for j = 0:numel(rows)
        activeM{j + 1} = BmpcReferenceBlocking(core, 'selected_normals', struct('Rows', rows(1:j)));
    end
    % Standard blocking: the first k references are free, the tail is common.
    standardM = cell(1, 5);
    for j = 1:5
        standardM{j} = BmpcReferenceBlocking(core, 'prefix_tail', struct('Rank', j));
    end

    %% 2. Obtain the full P2 benchmark once at each state
    fullReducedCost = nan(1, nX);
    fullAccepted = false(1, nX);
    for i = 1:nX
        x = X(:, i);
        plan = P2.upper(x);
        if plan.accepted
            fullAccepted(i) = true;
            fullReducedCost(i) = reduced_objective(fullQP, x, plan.info.z);
        end
    end

    %% 3. Solve exported P2^M QPs and evaluate public Delta
    fprintf('[Quadrotor MB] P2.reducedQP(M)/Delta on %d design states, active ranks %d:%d.\n', nX, m, m + numel(rows));
    activeRank = (m:m + numel(rows)).';
    standardRank = m * (1:numel(standardM)).';
    active = eval_family(activeM, activeRank, X, fullReducedCost, fullAccepted, P2, true);
    standard = eval_family(standardM, standardRank, X, fullReducedCost, fullAccepted, P2, false);
    idx = paperRanks(:) - m + 1;
    feasible = active.feasible(idx);
    paired = sum(active.accepted(idx, :) & repmat(fullAccepted, numel(idx), 1), 2);
    T = table(activeRank(idx), feasible, repmat(nX, numel(idx), 1), ...
        paired, active.deltaAccepted(idx), active.meanGap(idx), ...
        active.meanDelta(idx), ...
        'VariableNames', {'Rank', 'Feasible', 'States', 'PairedForGap', ...
        'DeltaAccepted', 'MeanDegradation', 'MeanUpperBound'});

    %% 4. Export the paper table, Delta curves and statewise evidence
    d = struct('selectedRows', rows, 'X', X, 'times', times, 'groups', groups, ...
        'fullAccepted', fullAccepted, ...
        'active', active, 'standard', standard);
    activeRank = active.ranks;
    standardRank = standard.ranks;
    plotTable = table([repmat("Active normals", numel(activeRank), 1); ...
    repmat("Standard blocking", numel(standardRank), 1)], ...
        [activeRank; standardRank], ...
        [active.feasible(:); standard.feasible(:)], ...
        [active.deltaAccepted(:); standard.deltaAccepted(:)], ...
        [active.meanDelta(:); standard.meanDelta(:)], ...
        'VariableNames', {'Family', 'Rank', 'Feasible', 'DeltaAccepted', 'MeanDelta'});

    nX = size(d.X, 2);
    writetable(plotTable, fullfile(output, 'quadrotor_mb_mean_delta_curve.csv'));
    writetable(T, fullfile(output, 'quadrotor_mb_certificate.csv'));
    studyFile = fullfile(output, sprintf('quadrotor_mb_%dstate_study.mat', nX));
    save(studyFile, 'd', '-v7.3');
    write_plot(activeRank, active.meanDelta, standardRank, standard.meanDelta, output, visibility);
    fprintf('[Quadrotor MB] Paper table (%d PH/P2 samples; arithmetic means):\n', nX);
    disp(T);
    fprintf('[Quadrotor MB] Reference figure: %s\n', ...
        fullfile(output, 'quadrotor_mb_mean_delta_comparison.pdf'));
    fprintf('  CSV: %s\n', fullfile(output, 'quadrotor_mb_certificate.csv'));

end

function write_plot(ra, da, rs, ds, output, visibility)
    % Adapted from the colors/markers of Toy ToyMoveBlocking panel (a).
    fig = figure('Name', 'Quadrotor MB mean Delta (reference only)', ...
        'NumberTitle', 'off', 'Visible', visibility, 'Color', 'w', ...
        'Units', 'inches', 'Position', [1 1 5.4 3.3]);
    ax = axes('Parent', fig);
    hold(ax, 'on');
    stdColor = [.20 .20 .20];
    actColor = [0 0 1];
    p1 = plot(ax, rs, ds, '^-', 'Color', stdColor, 'MarkerFaceColor', stdColor, ...
        'LineWidth', 1.2, 'MarkerSize', 6);
    p2 = plot(ax, ra, da, 'o-', 'Color', actColor, 'MarkerFaceColor', actColor, ...
        'LineWidth', 1.2, 'MarkerSize', 4.5);
    xlabel(ax, 'Subspace rank', 'Interpreter', 'latex');
    ylabel(ax, 'Mean upper bound $\Delta$', 'Interpreter', 'latex');
    xlim(ax, [min([ra(:); rs(:)]), max([ra(:); rs(:)])]);
    set(ax, 'XTick', rs(:).', 'Box', 'on', 'LineWidth', 0.7, ...
        'FontSize', 11, 'TickLabelInterpreter', 'latex');
    legend(ax, [p1 p2], {'standard blocking', 'active-set completion'}, ...
        'Interpreter', 'latex', 'Location', 'northeast', 'Box', 'off');
    vals = [da(:); ds(:)];
    vals = vals(isfinite(vals) & vals >= 0);
    if ~isempty(vals)
        ylim(ax, [0, 1.1 * max(vals)]);
    end
    text(ax, .02, .98, '(a)', 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', 12);
    name = fullfile(output, 'quadrotor_mb_mean_delta_comparison');
    set(fig, 'PaperPosition', [0 0 5.4 3.3], 'PaperSize', [5.4 3.3]);
    set(fig, 'Renderer', 'painters');
    saveas(fig, [name, '.pdf'], 'pdf');
    saveas(fig, [name, '.fig'], 'fig');
    exportgraphics(fig, [name, '.png'], 'Resolution', 300);
    if strcmpi(visibility, 'off')
        close(fig);
    end
end

function fam = eval_family(matrices, ranks, X, fullReducedCost, fullAccepted, P2, calculateGap)
    % The public offline solver factors each reduced P_2^M QP once; only
    % f(x) and b(x) change over states. No terminal-set recomputation.
    nr = numel(matrices);
    ns = size(X, 2);
    accepted = false(nr, ns);
    deltaOK = false(nr, ns);
    delta = nan(nr, ns);
    gap = nan(nr, ns);
    solverOptions = bmpc_solver_options();
    for j = 1:nr
        view = P2.reducedQP(matrices{j});
        solve = BilevelMPCOfflineQP(view, solverOptions);
        for k = 1:ns
            x = X(:, k);
            % Numerical rejection is returned as accepted=false by the common
            % offline QP; unexpected software errors must not be hidden.
            candidate = solve(x);
            if ~candidate.accepted
                continue;
            end
            U = candidate.U;
            accepted(j, k) = true;
            if calculateGap && fullAccepted(k)
                % Both QPs share the same U=D*x offset, so the omitted
                % state-only cost cancels when evaluated at this SAME x.
                g = reduced_objective(view, x, candidate.z) - fullReducedCost(k);
                gap(j, k) = max(0, g); % tolerate roundoff relative to full P2
            end
            % Theorem 3 bound for the accepted nominal reduced-QP candidate.
            dv = P2.Delta(x, U); % Theorem-3 certificate checks physical feasibility.
            deltaOK(j, k) = true;
            delta(j, k) = dv;
        end
    end
    feasible = sum(accepted, 2);
    deltaAccepted = sum(deltaOK, 2);
    meanDelta = nan(nr, 1);
    meanGap = nan(nr, 1);
    for j = 1:nr
        if deltaAccepted(j) > 0
            meanDelta(j) = mean(delta(j, deltaOK(j, :)));
        end
        ids = accepted(j, :) & isfinite(gap(j, :));
        if any(ids)
            meanGap(j) = mean(gap(j, ids));
        end
    end
    fam = struct('ranks', ranks(:), 'accepted', accepted, 'deltaOK', deltaOK, ...
        'delta', delta, 'gap', gap, ...
        'feasible', feasible, 'deltaAccepted', deltaAccepted, ...
        'meanDelta', meanDelta, 'meanGap', meanGap);
end

function v = reduced_objective(view, x, z)
    % Published P2^M quadratic objective, omitting only terms independent of z.
    % This is used for both full and blocked plans at the same physical state.
    a = view.affine;
    v = .5 * z.' * view.H * z + (a.Fx * x + a.f0).' * z;
end

function check_study_dimensions(core, XPH, XP2, rows, paperRanks)
    % Only dimensions and valid constraint rows are mathematical requirements.
    assert(size(XPH, 1) == core.dimensions.n && size(XP2, 1) == core.dimensions.n && ...
        all(rows >= 1 & rows <= size(core.lower.A, 1)) && ...
        numel(unique(rows)) == numel(rows) && ...
        all(ismember(paperRanks, core.dimensions.m:(core.dimensions.m + numel(rows)))), ...
        'QuadrotorMBStudy:Input', 'Incompatible states, ranks, or constraint rows.');
end
