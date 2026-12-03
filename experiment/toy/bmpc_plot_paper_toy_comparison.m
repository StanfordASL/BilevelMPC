function fig = bmpc_plot_paper_toy_comparison(result, core, problem, settings)
    %BMPC_PLOT_PAPER_TOY_COMPARISON Render the two Toy comparison figures

    S = result.solutions;
    ms = result.multistart;
    globalP1 = result.globalP1;
    subP1 = result.representativeSuboptimalP1;
    plotStyle = settings.Plot;
    nMultistart = settings.P1Multistarts;
    V2 = S.P2.f;
    lowerBounds = core.inputBounds;
    upperBounds = problem.upper.constraints.bounds;
    terminalRhs = core.terminal.hf(:);
    xInitial = settings.InitialState(:);
    N = core.dimensions.N;
    tU = core.sampleTime * (0:N - 1);
    tX = core.sampleTime * (0:N);
    XH = [xInitial, reshape(S.PH.X, core.dimensions.n, N)];
    X2 = [xInitial, reshape(S.P2.X, core.dimensions.n, N)];
    RH = physical_position_reference(core, S.PH.Theta);
    R2 = physical_position_reference(core, S.P2.Theta);
    R1g = physical_position_reference(core, globalP1.Theta);
    X1s = [xInitial, reshape(subP1.X, core.dimensions.n, N)];
    R1s = physical_position_reference(core, subP1.Theta);

    lw = plotStyle.lineWidth;
    lw2 = plotStyle.emphasisLineWidth;
    markerSize = 1.5 * plotStyle.markerSize;
    markerSmall = plotStyle.smallMarkerSize;
    cPH = [0 0 0];
    sPH = '-';
    mPH = markerSize;
    cP2 = [0 0 1];
    sP2 = '.-';
    mP2 = markerSize * 1.3;
    cP1g = [0 1 / 2 0];
    sP1g = 'o-';
    mP1g = markerSmall; % global
    cP1 = [1 0 0];
    sP1 = '^-';
    mP1 = markerSmall; % subopt
    cFL = [0.85 0.85 1];
    cFU = [0.85 1 0.85];
    cFail = [0 0 0];
    cBound = [0.1 0.1 0.1];

    %% INPUT & OUTPUT
    figSize = [7.16 5.0];
    fig = figure('Name', 'Compact BMPC comparison', 'NumberTitle', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1 1 figSize]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'tight', 'Padding', 'tight');

    % (a) Input sequence
    ax1 = nexttile(tl, 1);
    hold(ax1, 'on');
    patch(ax1, [tU(1), tU(1), tU(end), tU(end)], [lowerBounds.max, lowerBounds.min, lowerBounds.min, lowerBounds.max], ...
        cFL, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax1, tU, S.PH.U, sPH, 'Color', cPH, 'LineWidth', lw2, 'MarkerSize', mPH);
    plot(ax1, tU, S.P2.U, sP2, 'Color', cP2, 'LineWidth', lw2, 'MarkerSize', mP2);
    plot(ax1, tU, subP1.U, sP1, 'Color', cP1, 'LineWidth', lw2, 'MarkerSize', mP1, 'MarkerFaceColor', cP1);
    apply_series_limits(ax1, {S.PH.U, S.P2.U, conditional_series(subP1, 'U')}, 0, 0.15);
    xlabel(ax1, 'Time [s]', 'Interpreter', 'latex');
    ylabel(ax1, 'Input $u$', 'Interpreter', 'latex');
    add_panel_tag(ax1, '(a)');
    xlim(ax1, [tU(1), tX(end)]);
    yticks([lowerBounds.min, 0, lowerBounds.max]);
    yticklabels({num2str(lowerBounds.min), num2str(0), num2str(lowerBounds.max)});
    polish_axis(ax1);

    % (b) Position sequence
    ax2 = nexttile(tl, 2);
    hold(ax2, 'on');
    plot(ax2, tX, XH(1, :), sPH, 'Color', cPH, 'LineWidth', lw2, 'MarkerSize', mPH);
    plot(ax2, tX, X2(1, :), sP2, 'Color', cP2, 'LineWidth', lw2, 'MarkerSize', mP2);
    plot(ax2, tX, X1s(1, :), sP1, 'Color', cP1, 'LineWidth', lw2, 'MarkerSize', mP1, 'MarkerFaceColor', cP1);
    xlabel(ax2, 'Time [s]', 'Interpreter', 'latex');
    ylabel(ax2, 'Position $p$', 'Interpreter', 'latex');
    add_panel_tag(ax2, '(b)');
    xlim(ax2, [tX(1), tX(end)]);
    apply_series_limits(ax2, {XH(1, :), X2(1, :), conditional_row(X1s, 1)}, core.steady.x(1), 0.15);
    yticks([XH(1, 1), 0]);
    yticklabels({num2str(XH(1, 1)), num2str(0)});
    polish_axis(ax2);

    % (c) Velocity sequence
    ax3 = nexttile(tl, 3);
    hold(ax3, 'on');
    patch(ax3, [tX(2), tX(2), tX(end), tX(end)], [upperBounds.xMax(2), upperBounds.xMin(2), upperBounds.xMin(2), upperBounds.xMax(2)], ...
        cFU, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax3, [tX(end), tX(end)], [terminalRhs(1), -terminalRhs(2)], 'Color', cFL, 'LineWidth', lw2 * 20);
    plot(ax3, tX, XH(2, :), sPH, 'Color', cPH, 'LineWidth', lw2, 'MarkerSize', mPH);
    plot(ax3, tX, X2(2, :), sP2, 'Color', cP2, 'LineWidth', lw2, 'MarkerSize', mP2);
    plot(ax3, tX, X1s(2, :), sP1, 'Color', cP1, 'LineWidth', lw2, 'MarkerSize', mP1, 'MarkerFaceColor', cP1);
    xlabel(ax3, 'Time [s]', 'Interpreter', 'latex');
    ylabel(ax3, 'Velocity $v$', 'Interpreter', 'latex');
    add_panel_tag(ax3, '(c)');
    xlim(ax3, [tX(1), tX(end)]);
    apply_series_limits(ax3, {XH(2, :), X2(2, :), conditional_row(X1s, 2)}, core.steady.x(2), 0.15);
    yticks([upperBounds.xMin(2), 0, upperBounds.xMax(2)]);
    yticklabels({num2str(upperBounds.xMin(2)), num2str(0), num2str(upperBounds.xMax(2))});
    polish_axis(ax3);

    % Legend
    controllerStyles = {
    {sPH, 'Color', cPH, 'MarkerSize', mPH, 'LineWidth', lw2}, ...
        {sP2, 'Color', cP2, 'MarkerSize', mP2, 'LineWidth', lw2}, ...
        {sP1, 'Color', cP1, 'MarkerSize', mP1, 'LineWidth', lw2, 'MarkerFaceColor', cP1}, ...
        {'LineStyle', '-', 'Color', cFL, 'LineWidth', lw2 * 8}, ...
        {'LineStyle', '-', 'Color', cFU, 'LineWidth', lw2 * 8}
    };
    controllerLabels = {'$P_{\rm H}$', '$P_2=P_{\rm C}=P_1$(global)', '$P_1$(worst local)', 'Lower feasible', 'Upper feasible'};
    ax4 = nexttile(tl, 4);
    leg = add_top_figure_legend(ax4, controllerStyles, controllerLabels, [0 0.93 1 0.045], 'latex');
    leg.Layout.Tile = 4;

    set(findall(fig, '-property', 'FontSize'), 'FontSize', plotStyle.fontSize);
    set(findall(fig, 'Type', 'Legend'), 'FontSize', plotStyle.legendFontSize);
    set(findall(fig, 'Type', 'Axes'), 'FontSize', plotStyle.fontSize - 2);

    if ~isfolder(settings.OutputDir)
        mkdir(settings.OutputDir);
    end
    mysaveplot(fig, fullfile(settings.OutputDir, 'comparison_compact'), figSize);

    %% REFERENCE & VALUE GAP

    gapFig = [];
    if nMultistart > 0
        gapFigSize = [7.16 3];
        gapFig = figure('Name', 'Refenrece and gap', 'NumberTitle', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1 1 gapFigSize]);
        gaptl = tiledlayout(gapFig, 1, 2, 'TileSpacing', "tight", 'Padding', "tight");

        % (a) Reference sequence given to lower MPC
        gapAx1 = nexttile(gaptl, 1);
        hold(gapAx1, 'on');
        plot(gapAx1, tU, RH, sPH, 'Color', cPH, 'LineWidth', lw, 'MarkerSize', mPH, 'DisplayName', '$P_{\rm H}$');
        plot(gapAx1, tU, R2, sP2, 'Color', cP2, 'LineWidth', lw, 'MarkerSize', mP2, 'DisplayName', '$P_2$');
        plot(gapAx1, tU, R1g, sP1g, 'Color', cP1g, 'LineWidth', lw, 'MarkerSize', mP1g, 'DisplayName', '$P_1$(global)');
        plot(gapAx1, tU, R1s, sP1, 'Color', cP1, 'LineWidth', lw, 'MarkerSize', mP1, 'DisplayName', '$P_1$(worst local)', 'MarkerFaceColor', cP1);

        xlabel(gapAx1, 'Time [s]', 'Interpreter', 'latex');
        ylabel(gapAx1, 'Reference $\theta$', 'Interpreter', 'latex');
        gapAx1Legend = legend(gapAx1, 'Interpreter', 'latex', 'Location', 'northeast', 'NumColumns', 2);
        compact_legend(gapAx1Legend);
        add_panel_tag(gapAx1, '(a)');
        xlim(gapAx1, [tU(1), tX(end)]);
        apply_series_limits(gapAx1, {RH, R2, R1g}, settings.StopPosition, 0.25);
        polish_axis(gapAx1);

        % (b) Optimality gap
        gapAx2 = nexttile(gaptl, 2);
        hold(gapAx2, 'on');
        gapTolAbs = settings.Comparison.globalGapTolerance * max(1, abs(V2));
        plot_multistart_status(gapAx2, ms, gapTolAbs, cP1g, cP1, cFail, cBound);
        xlabel(gapAx2, 'Sorted initialization index', 'Interpreter', 'latex');
        ylabel(gapAx2, '$V_1-V_2$', 'Interpreter', 'latex');
        text(gapAx2, 0.98, 0.96, sprintf('%d/%d global', ms.nGlobal, nMultistart), ...
            'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
            'Interpreter', 'latex', 'FontSize', plotStyle.annotationFontSize, ...
            'BackgroundColor', 'w', 'Margin', 0.4);
        gapAx2Legend = legend(gapAx2, 'Interpreter', 'latex', 'Location', 'southeast');
        add_panel_tag(gapAx2, '(b)');
        compact_legend(gapAx2Legend);
        polish_axis(gapAx2);

        set(findall(gapFig, '-property', 'FontSize'), 'FontSize', plotStyle.fontSize);
        set(findall(gapFig, 'Type', 'Legend'), 'FontSize', plotStyle.legendFontSize);
        set(findall(gapFig, 'Type', 'Axes'), 'FontSize', plotStyle.fontSize - 1);
        mysaveplot(gapFig, fullfile(settings.OutputDir, 'comparison_multistart_gap_supplement'), gapFigSize);
    end

end

function pRef = physical_position_reference(core, TH)
    %PHYSICAL_POSITION_REFERENCE Convert theta to the physical position target.

    if isempty(TH)
        pRef = [];
        return
    end
    pRef = core.steady.Zx(1, :) * reshape(TH, size(core.steady.Zx, 2), []);
end

function plot_multistart_status(ax, ms, gapTol, cGlobal, cSub, cFail, cBound)
    %PLOT_MULTISTART_STATUS Plot gaps without letting failed extreme iterates
    %set the graphical scale.

    n = ms.nStarts;
    gaps = max(ms.gap, 0);
    finiteGap = isfinite(gaps);

    category = 3 * ones(1, n); % failed last
    category(ms.suboptimalConverged) = 2;
    category(ms.globalSuccess) = 1;
    secondary = gaps;
    secondary(~finiteGap) = inf;
    [~, order] = sortrows([category(:), secondary(:)], [1 2]);

    globalMask = ms.globalSuccess(order);
    subMask = ms.suboptimalConverged(order);
    failMask = ms.solverFailed(order);
    orderedGap = gaps(order);
    x = 1:n;

    yFloor = 1e-10;
    globalY = max(orderedGap, yFloor);
    subY = max(orderedGap, yFloor);
    yUpper = max([globalY(globalMask), subY(subMask)]);

    if any(globalMask)
        semilogy(ax, x(globalMask), globalY(globalMask), 'o', ...
            'Color', cGlobal, 'MarkerFaceColor', 'w', 'MarkerSize', 4.5, ...
            'LineWidth', 0.75, 'DisplayName', 'global');
    end
    if any(subMask)
        xsub = x(subMask);
        ysub = subY(subMask);
        semilogy(ax, xsub, ysub, '^', ...
            'Color', cSub, 'MarkerFaceColor', 'w', 'MarkerSize', 4, ...
            'LineWidth', 0.75, 'DisplayName', 'local');
        iworst = numel(ysub);
        semilogy(ax, xsub(iworst), ysub(iworst), '^', ...
            'Color', cSub, 'MarkerFaceColor', cSub, 'MarkerSize', 4, ...
            'LineWidth', 0.75, 'DisplayName', 'worst local');
        text(ax, xsub(iworst), ysub(iworst), 'worst', ...
            'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
            'Interpreter', 'latex', 'FontSize', 10, ...
            'BackgroundColor', 'w', 'Margin', 0.4);
    end
    if any(failMask)
        semilogy(ax, x(failMask), repmat(max(yUpper, 10 ^ 2), 1, sum(failMask)), 'x', ...
            'Color', cFail, 'MarkerSize', 5, 'LineWidth', 0.75, 'DisplayName', 'solver failed');
    end

    % yline(ax,gapTol,':','Color',cBound,'LineWidth',0.75,'DisplayName','global tolerance');
    xlim(ax, [0.5, n+0.5]);
    ylim(ax, [yFloor, max(1.5 * yUpper, 10 ^ 5)]);
    ax.YScale = 'log';

end

function values = conditional_series(record, fieldName)
    %CONDITIONAL_SERIES Return an optional solution field as a numeric series.
    values = [];
    if ~isempty(record) && isstruct(record) && isfield(record, fieldName)
        values = record.(fieldName);
    end
end

function values = conditional_row(matrix, rowIndex)
    %CONDITIONAL_ROW Return a row from an optional matrix.
    values = [];
    if ~isempty(matrix) && size(matrix, 1) >= rowIndex
        values = matrix(rowIndex, :);
    end
end

function apply_series_limits(ax, series, referenceValues, marginFraction)
    %APPLY_SERIES_LIMITS Tight data-driven limits without hiding references.
    if nargin < 4 || isempty(marginFraction)
        marginFraction = 0.08;
    end
    values = zeros(0, 1);
    for i = 1:numel(series)
        s = series{i};
        s = s(:);
        values = [values; s(isfinite(s))]; %#ok<AGROW>
    end
    referenceValues = referenceValues(:);
    values = [values; referenceValues(isfinite(referenceValues))];
    if isempty(values)
        return
    end
    lo = min(values);
    hi = max(values);
    span = hi - lo;
    if span <= 100 * eps(max(1, max(abs(values))))
        span = max(1, abs(hi));
    end
    margin = marginFraction * span;
    ylim(ax, [lo-margin / 2, hi+margin]);
end

function polish_axis(ax)
    grid(ax, 'on');
    box(ax, 'on');
    ax.Layer = 'top';
    ax.LineWidth = 0.75;
    if isprop(ax, 'GridAlpha')
        ax.GridAlpha = 0.15;
    end
    if isprop(ax, 'MinorGridAlpha')
        ax.MinorGridAlpha = 0.08;
    end
end

function add_panel_tag(ax, tag)
    %ADD_PANEL_TAG Place the panel identifier.
    text(ax, 0.018, 1, tag, 'Units', 'normalized', ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
        'Interpreter', 'none', 'FontWeight', 'bold', 'FontSize', 12, ...
        'Margin', 0.45, 'Clipping', 'on', ...
        'Color', [0.10 0.10 0.10], 'FontName', 'Times New Roman');
end

function lgd = add_top_figure_legend(ax, styles, labels, position, interpreter)
    %ADD_TOP_FIGURE_LEGEND Robust common legend independent of tiled axes.
    ax.Visible = 'off';
    hold(ax, 'on');
    handles = gobjects(1, numel(styles));
    for i = 1:numel(styles)
        args = styles{i};
        handles(i) = plot(ax, NaN, NaN, args{:});
    end
    lgd = legend(handles, labels, 'Interpreter', interpreter, 'Orientation', 'vertical');
    lgd.Units = 'normalized';
    lgd.Position = position;
    if isprop(lgd, 'AutoUpdate')
        lgd.AutoUpdate = 'off';
    end
end

function compact_legend(lgd)
    if isprop(lgd, 'ItemTokenSize')
        lgd.ItemTokenSize = [15 8];
    end
end
