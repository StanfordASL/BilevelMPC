function fig = bmpc_plot_paper_toy_move_blocking(result, core, settings)
    %BMPC_PLOT_PAPER_TOY_MOVE_BLOCKING Four-panel Toy blocking figure (postprocess only).
    % The data are the actual public-law experiment result returned by ToyMoveBlocking;
    % no additional plotting schema, solver call, or model preparation is needed.
    % Evaluation metrics correspond to ascending rank prefixes of each family.
    rStd = result.standard.rank;
    gStd = result.standard.gap;
    bStd = result.standard.bound;
    btStd = result.standard.tightBound;
    rAct = result.active.rank;
    gAct = result.active.gap;
    bAct = result.active.bound;
    btAct = result.active.tightBound;
    mStd = result.standard.metrics;
    mAct = result.active.metrics;
    rStdEval = rStd(1:numel(mStd.reconstruction));
    rActEval = rAct(1:numel(mAct.reconstruction));
    map = result.map;
    rankMatched = result.rankMatched;
    trainStates = result.trainStates;

    % Plot and publication choices belong to ToyExperiment, not the QP.
    plotStyle = settings.Plot;
    blocking = settings.Blocking;
    x0 = settings.InitialState(:);
    cStd = [1 0 0];
    cAct = [0 0 1];
    lw = plotStyle.lineWidth;
    lw2 = plotStyle.emphasisLineWidth;
    ms = plotStyle.smallMarkerSize;
    ms2 = 1.5 * plotStyle.markerSize;

    fig = figure('Name', 'Move-blocking summary', 'NumberTitle', 'off', ...
        'Color', 'w', 'Units', 'inches', 'Position', [1 1 7.16 6]);
    tl = tiledlayout(fig, 2, 8, 'TileSpacing', 'tight', 'Padding', 'tight');
    reserve_top(tl, 0.05);
    add_family_legend(fig, cStd, cAct, lw2, ms);

    % (a) Nominal degradation and standard-family certificates
    ax = nexttile(tl, [1 4]);
    hold(ax, 'on');
    % Standard blocking
    plot(ax, rStd, gStd, '^-', 'Color', cStd, 'MarkerFaceColor', cStd, 'LineWidth', lw2, 'MarkerSize', ms);
    plot(ax, rStd, btStd, ':' , 'Color', cStd, 'MarkerFaceColor', cStd, 'LineWidth', lw2, 'MarkerSize', ms2); % Delta_c
    plot(ax, rStd, bStd, '--', 'Color', cStd, 'MarkerFaceColor', cStd, 'LineWidth', lw2, 'MarkerSize', ms2); % Delta
    % Active-set blocking
    plot(ax, rAct, gAct, 'o-', 'Color', cAct, 'MarkerFaceColor', cAct, 'LineWidth', lw2, 'MarkerSize', ms);
    plot(ax, rAct, btAct, ':' , 'Color', cAct, 'MarkerFaceColor', cAct, 'LineWidth', lw2, 'MarkerSize', ms2); % Delta_c
    plot(ax, rAct, bAct, '--', 'Color', cAct, 'MarkerFaceColor', cAct, 'LineWidth', lw2, 'MarkerSize', ms2); % Delta
    % Dummy
    h0 = plot(ax, NaN, NaN, 'k-' , 'LineWidth', lw2, 'MarkerSize', ms2);
    h2 = plot(ax, NaN, NaN, 'k:' , 'LineWidth', 1.5 * lw2, 'MarkerSize', ms2); % Delta_c
    h1 = plot(ax, NaN, NaN, 'k--', 'LineWidth', lw2, 'MarkerSize', ms2); % Delta

    xlabel(ax, 'Subspace rank', 'Interpreter', 'latex');
    ylabel(ax, 'Degradation', 'Interpreter', 'latex');
    xlim(ax, [1, max(rStd)]);
    ax.XTick = rStd;
    y = [gStd, gAct, bStd, btStd];
    y = y(isfinite(y) & y >= 0);
    if ~isempty(y);
        ylim(ax, [0, ceil(1.1 * max(y))]);
    end
    panel_tag(ax, '(a)');
    lg = legend(ax, [h0 h1 h2], {'degradation', 'upper bound $\Delta$', ['tighter bound $\Delta_{', num2str(blocking.nearActiveTolerance), '}$']}, ...
        'Interpreter', 'latex', 'Location', 'northeast');
    compact_legend(lg);
    polish(ax);

    % (b) Evaluation-grid rates
    ax = nexttile(tl, [1 4]);
    hold(ax, 'on');
    plot(ax, rStdEval, mStd.reconstruction, '^-', 'Color', cStd, 'MarkerFaceColor', cStd, 'LineWidth', lw2, 'MarkerSize', ms);
    plot(ax, rActEval, mAct.reconstruction, 'o-', 'Color', cAct, 'MarkerFaceColor', cAct, 'LineWidth', lw2, 'MarkerSize', ms);
    plot(ax, rStdEval, mStd.dominance, '^:', 'Color', cStd, 'MarkerFaceColor', cStd, 'LineWidth', lw2, 'MarkerSize', ms);
    plot(ax, rActEval, mAct.dominance, 'o:', 'Color', cAct, 'MarkerFaceColor', cAct, 'LineWidth', lw2, 'MarkerSize', ms);
    hr = plot(ax, NaN, NaN, 'k-', 'LineWidth', lw2);
    hd = plot(ax, NaN, NaN, 'k:', 'LineWidth', lw2);
    xlabel(ax, 'Subspace rank', 'Interpreter', 'latex');
    ylabel(ax, 'Coverage', 'Interpreter', 'latex');
    xlim(ax, [1, max([rStdEval, rActEval])]);
    ylim(ax, [0.0 1.1]);
    ax.XTick = 1:max([rStdEval, rActEval]);
    ax.YTick = 0:0.2:1;
    panel_tag(ax, '(b)');
    lg = legend(ax, [hr hd], {'reconstruction', 'upper dominance'}, ...
        'Interpreter', 'latex', 'Location', 'southeast');
    compact_legend(lg);
    polish(ax);

    % (c) State-plane map
    ax = nexttile(tl, [1 6]);
    hold(ax, 'on');
    h = gobjects(0);
    labels = {};
    % Outside upper-feasible domain
    if any(map.outsideXHU)
        h(end + 1) = plot(ax, map.states(1, map.outsideXHU), ...
            map.states(2, map.outsideXHU), '.', 'MarkerSize', 2 * ms, 'Color', [0.5 0.5 0.5]); %#ok<AGROW>
        labels{end + 1} = ['outside $\mathcal{X}_{\rm H}^{\rm U}$' newline '(not counted)']; %#ok<AGROW>
    end
    % Not reconstructed
    h(end + 1) = scatter(ax, map.states(1, map.notReconstructed), ...
        map.states(2, map.notReconstructed), 8 * ms, cAct, ...
        'o', 'LineWidth', lw); %#ok<AGROW>
    labels{end + 1} = 'not reconstructed'; %#ok<AGROW>
    % Reconstructed (not certified)
    h(end + 1) = scatter(ax, map.states(1, map.reconstructedOnly), ...
        map.states(2, map.reconstructedOnly), 8 * ms, cAct, 'filled'); %#ok<AGROW>
    labels{end + 1} = 'reconstructed'; %#ok<AGROW>
    % Certified
    scatter(ax, map.states(1, map.certifiedAndReconstructed), ...
        map.states(2, map.certifiedAndReconstructed), 8 * ms, cAct, 'filled'); %#ok<AGROW>
    % Training points
    h(end + 1) = plot(ax, trainStates(1, :), trainStates(2, :), 'mx', ...
        'MarkerSize', 2.5 * ms, 'LineWidth', lw2); %#ok<AGROW>
    labels{end + 1} = 'training'; %#ok<AGROW>

    % PH trajectory
    if ~isempty(map.PH)
        k = map.PH.numSteps + 1;
        h(end + 1) = plot(ax, map.PH.X(1, 1:k), map.PH.X(2, 1:k), '-k', 'LineWidth', lw2);
        labels{end + 1} = '$P_{\rm H}$ trajectory';
    end
    % Initial point
    plot(ax, x0(1), x0(2), 'ko', 'MarkerSize', ms);
    text(ax, x0(1) - 0.02, x0(2), '$x_0$', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
        'Interpreter', 'latex', 'FontSize', plotStyle.annotationFontSize);
    % Optimal steady-state
    plot(ax, core.steady.x(1), core.steady.x(2), 'ko', 'MarkerSize', ms);
    text(ax, core.steady.x(1) + 0.02, core.steady.x(2), '$x_\infty$', ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
        'Interpreter', 'latex', 'FontSize', plotStyle.annotationFontSize);

    xlabel(ax, 'Position $p$', 'Interpreter', 'latex');
    ylabel(ax, 'Velocity $v$', 'Interpreter', 'latex');
    axis(ax, 'equal');
    xlim(ax, [-1.1 0.1]);
    ylim(ax, [0 0.6]);
    panel_tag(ax, '(c)');
    text(ax, 0.98, 0.97, [sprintf('Rank %d; Reconstruction coverage %.0f', rankMatched.rank, 100 * map.coverage), '\%'], ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Interpreter', 'latex', ...
        'BackgroundColor', 'w', 'Margin', 0.3, 'FontSize', plotStyle.annotationFontSize);
    polish(ax);

    lg = legend(h, labels, 'Interpreter', 'latex');
    lg.Layout.Tile = [15 16];
    compact_legend(lg);

    set(findall(fig, '-property', 'FontSize'), 'FontSize', plotStyle.fontSize);
    set(findall(fig, 'Type', 'Legend'), 'FontSize', plotStyle.legendFontSize);
    set(findall(fig, 'Type', 'Axes'), 'FontSize', plotStyle.fontSize - 2);
    if ~isfolder(settings.OutputDir)
        mkdir(settings.OutputDir);
    end
    mysaveplot(fig, fullfile(settings.OutputDir, 'move_blocking_summary'), [7.16 6]);
end

function add_family_legend(fig, cStd, cAct, lw, ms)
    ax = axes('Parent', fig, 'Position', [0 0.94 1 0.05], ...
        'Visible', 'off', 'HandleVisibility', 'off');
    hold(ax, 'on');
    h1 = plot(ax, NaN, NaN, '^', 'Color', cStd, 'MarkerFaceColor', cStd, 'LineWidth', lw, 'MarkerSize', ms);
    h2 = plot(ax, NaN, NaN, 'o', 'Color', cAct, 'MarkerFaceColor', cAct, 'LineWidth', lw, 'MarkerSize', ms);
    lg = legend(ax, [h1 h2], {'standard blocking', 'active-set blocking'}, 'Orientation', 'horizontal', 'Interpreter', 'latex');
    lg.Units = 'normalized';
    lg.Position = [0.37 0.952 0.26 0.04];
    if isprop(lg, 'NumColumns');
        lg.NumColumns = 2;
    end
    compact_legend(lg);
end

function reserve_top(tl, fraction)
    if isprop(tl, 'OuterPosition')
        tl.OuterPosition = [0 0 1 1-fraction];
    end
end

function panel_tag(ax, tag)
    %ADD_PANEL_TAG Place the panel identifier.
    text(ax, 0.018, 0.99, tag, 'Units', 'normalized', ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
        'Interpreter', 'none', 'FontWeight', 'bold', 'FontSize', 12, ...
        'BackgroundColor', 'w', 'Margin', 0.3, 'Clipping', 'on', ...
        'Color', [0.10 0.10 0.10], 'FontName', 'Times New Roman');
end

function polish(ax)
    grid(ax, 'on');
    box(ax, 'on');
    ax.Layer = 'top';
    ax.LineWidth = 0.75;
    if isprop(ax, 'GridAlpha');
        ax.GridAlpha = 0.15;
    end
    if isprop(ax, 'MinorGridAlpha');
        ax.MinorGridAlpha = 0.08;
    end
end

function compact_legend(lg)
    if isprop(lg, 'ItemTokenSize');
        lg.ItemTokenSize = [13 8];
    end
end
