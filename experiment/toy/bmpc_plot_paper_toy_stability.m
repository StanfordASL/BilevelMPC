function fig = bmpc_plot_paper_toy_stability(result, core, stability, ellipse, plotStyle, outputDir)
    %BMPC_PLOT_PAPER_TOY_STABILITY Figure-only postprocessing of ToyStability.
    % Reuses the experiment's actual result, without constructing a parallel
    % report schema or re-running a controller. None of these operations enters
    % the canonical optimization, control feedback, or Lyapunov certificate.
    PH = result.PH;
    P2 = result.P2;
    P2stab = result.P2stab;
    x0 = result.representativeInitialState;
    xP2eq = result.P2equilibriumEstimate;
    boundaryRuns = result.boundaryRuns;
    vHraw = result.normalizedLyapunov.PH;
    v2raw = result.normalizedLyapunov.P2;
    vSraw = result.normalizedLyapunov.P2stab;
    alphaEnvelopeRaw = result.normalizedLyapunov.alphaEnvelope;
    plotFloor = result.normalizedLyapunov.plotFloor;
    kgrid = 0:P2stab.numSteps;

    %% Four-panel publication figure
    figSize = [7.16 6];
    fig = figure('Name', 'Stability-preserving BMPC', ...
        'NumberTitle', 'off', 'Color', 'w', 'Units', 'inches', ...
        'Position', [1 1 figSize]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'tight', 'Padding', 'tight');
    reserve_top_band(tl, 0.07);

    cH = [0 0 0];
    c2 = [0 0 1];
    cS = [0 0.5 0];
    cBoundary = [0.82 0.82 0.82];
    cRegion = [0.96 0.96 0.96];
    lw = plotStyle.lineWidth;
    lw2 = plotStyle.emphasisLineWidth;
    ms2 = plotStyle.markerSize;

    % (a) Positive invariance and closed-loop behavior
    ax1 = nexttile(tl, 1);
    hold(ax1, 'on');
    % Invariant set
    patch(ax1, ellipse(1, :), ellipse(2, :), cRegion, 'EdgeColor', 'none');
    plot(ax1, ellipse(1, :), ellipse(2, :), 'k:', 'LineWidth', lw);
    % Flow lines
    for j = 1:numel(boundaryRuns)
        boundaryPath = boundaryRuns{j}.X(:, 1:boundaryRuns{j}.numSteps + 1);
        plot(ax1, boundaryPath(1, :), boundaryPath(2, :), '-', ...
            'Color', cBoundary, 'LineWidth', 0.45);
    end
    % Closed-loop trajectories
    plot(ax1, PH.X(1, 1:PH.numSteps + 1), PH.X(2, 1:PH.numSteps + 1), ...
        '--', 'Color', cH, 'LineWidth', lw2);
    plot(ax1, P2.X(1, 1:P2.numSteps + 1), P2.X(2, 1:P2.numSteps + 1), ...
        '-.', 'Color', c2, 'LineWidth', lw2);
    plot(ax1, P2stab.X(1, 1:P2stab.numSteps + 1), P2stab.X(2, 1:P2stab.numSteps + 1), ...
        '-' , 'Color', cS, 'LineWidth', lw2);
    % Points
    plot(ax1, x0(1), x0(2), 'o', 'Color', 'k', 'MarkerSize', ms2, 'LineWidth', lw2);
    plot(ax1, core.steady.x(1), core.steady.x(2), 'o', 'Color', cS, 'MarkerSize', ms2, 'LineWidth', lw2);
    plot(ax1, xP2eq(1), xP2eq(2), 'o', 'Color', c2, 'MarkerSize', ms2, 'LineWidth', lw2);

    xlabel(ax1, 'Position $p$', 'Interpreter', 'latex');
    ylabel(ax1, 'Velocity $v$', 'Interpreter', 'latex');
    add_panel_tag(ax1, '(a)');
    axis(ax1, 'equal');
    phaseData = [ellipse, PH.X(:, 1:PH.numSteps+1), ...
    P2.X(:, 1:P2.numSteps+1), P2stab.X(:, 1:P2stab.numSteps+1), xP2eq];
    apply_phase_limits(ax1, phaseData);
    text(ax1, x0(1), x0(2), '$x_0$', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'center', 'Interpreter', 'latex');
    text(ax1, xP2eq(1), xP2eq(2), '$x_{2,\rm eq}$', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Interpreter', 'latex', 'Color', c2);
    text(ax1, core.steady.x(1), core.steady.x(2), '$x_\infty$', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'Interpreter', 'latex', 'Color', cS);
    text(ax1, -0.1, -0.27, '$\mathcal X_{\rm L}^{\rm lv}(\gamma)$', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
        'Interpreter', 'latex', 'Color', [0.25 0.25 0.25]);
    polish_axis(ax1);

    % (b) Normalized Lyapunov value and prescribed envelope
    ax2 = nexttile(tl, 2);
    hold(ax2, 'on');
    vH = max(vHraw, plotFloor);
    v2 = max(v2raw, plotFloor);
    vS = max(vSraw, plotFloor);
    % Results
    plot(ax2, PH.T(1:PH.numSteps + 1), vH, '--', 'Color', cH, 'LineWidth', lw2);
    plot(ax2, P2.T(1:P2.numSteps + 1), v2, '-.', 'Color', c2, 'LineWidth', lw2);
    plot(ax2, P2stab.T(1:P2stab.numSteps + 1), vS, '-', 'Color', cS, 'LineWidth', lw2);
    % Theoretical ratio
    plot(ax2, P2stab.T(1:P2stab.numSteps + 1), max(alphaEnvelopeRaw, plotFloor), 'k:', 'LineWidth', lw2);
    alphaLabelIndex = max(2, numel(kgrid) - 8);
    text(ax2, P2stab.T(alphaLabelIndex), ...
        max(alphaEnvelopeRaw(alphaLabelIndex), plotFloor), ...
        sprintf('$%.2f^k$', stability.alpha), ...
        'Interpreter', 'latex', 'FontSize', plotStyle.annotationFontSize, ...
        'Color', [0.25 0.25 0.25], ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');

    ax2.YScale = 'log';
    ylim(ax2, [plotFloor, 100]);
    xlim(ax2, [0, P2stab.T(end)]);
    xlabel(ax2, 'Time [s]', 'Interpreter', 'latex');
    ylabel(ax2, '$V_{\rm L}(x_k)/V_{\rm L}(x_0)$', 'Interpreter', 'latex');
    add_panel_tag(ax2, '(b)');

    ax2.YTick = 10 .^ (-8:2:0);
    polish_axis(ax2);
    ax2.YMinorGrid = 'on';

    % (c) Position response
    ax3 = nexttile(tl, 3);
    hold(ax3, 'on');
    plot(ax3, PH.T(1:PH.numSteps + 1), PH.X(1, 1:PH.numSteps + 1), '--', 'Color', cH, 'LineWidth', lw2);
    plot(ax3, P2.T(1:P2.numSteps + 1), P2.X(1, 1:P2.numSteps + 1), '-.', 'Color', c2, 'LineWidth', lw2);
    plot(ax3, P2stab.T(1:P2stab.numSteps + 1), P2stab.X(1, 1:P2stab.numSteps + 1), '-', 'Color', cS, 'LineWidth', lw2);
    yline(ax3, core.steady.x(1), ':', 'Color', cS, 'LineWidth', lw2);
    yline(ax3, xP2eq(1), ':', 'Color', c2, 'LineWidth', lw2);

    xlim(ax3, [0, P2stab.T(end)]);
    apply_series_limits(ax3, {PH.X(1, 1:PH.numSteps + 1), ...
        P2.X(1, 1:P2.numSteps + 1), P2stab.X(1, 1:P2stab.numSteps + 1)}, [core.steady.x(1), xP2eq(1)]);
    xlabel(ax3, 'Time [s]', 'Interpreter', 'latex');
    ylabel(ax3, 'Position $p$', 'Interpreter', 'latex');
    add_panel_tag(ax3, '(c)');
    xLabelPosition = 0.985 * P2stab.T(end);
    text(ax3, xLabelPosition, core.steady.x(1), '$p_\infty$', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', 'Interpreter', 'latex', 'Color', cS);
    text(ax3, xLabelPosition, xP2eq(1), '$p_{2,\rm eq}$', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', 'Interpreter', 'latex', 'Color', c2);
    polish_axis(ax3);

    % (d) Velocity response
    ax4 = nexttile(tl, 4);
    hold(ax4, 'on');
    plot(ax4, PH.T(1:PH.numSteps + 1), PH.X(2, 1:PH.numSteps + 1), '--', 'Color', cH, 'LineWidth', lw2);
    plot(ax4, P2.T(1:P2.numSteps + 1), P2.X(2, 1:P2.numSteps + 1), '-.', 'Color', c2, 'LineWidth', lw2);
    plot(ax4, P2stab.T(1:P2stab.numSteps + 1), P2stab.X(2, 1:P2stab.numSteps + 1), '-', 'Color', cS, 'LineWidth', lw2);
    yline(ax4, core.steady.x(2), ':', 'Color', cS, 'LineWidth', lw2);

    xlim(ax4, [0, P2stab.T(end)]);
    apply_series_limits(ax4, {PH.X(2, 1:PH.numSteps + 1), ...
        P2.X(2, 1:P2.numSteps + 1), P2stab.X(2, 1:P2stab.numSteps + 1)}, [core.steady.x(2), xP2eq(2)]);
    xlabel(ax4, 'Time [s]', 'Interpreter', 'latex');
    ylabel(ax4, 'Velocity $v$', 'Interpreter', 'latex');
    add_panel_tag(ax4, '(d)');
    xLabelPosition = 0.985 * P2stab.T(end);
    text(ax4, xLabelPosition, core.steady.x(2), '$v_\infty$', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', 'Interpreter', 'latex', 'Color', cS);
    polish_axis(ax4);

    controllerStyles = {
    {'LineStyle', '--', 'Color', cH, 'LineWidth', lw}, ...
        {'LineStyle', '-.', 'Color', c2, 'LineWidth', lw}, ...
        {'LineStyle', '-', 'Color', cS, 'LineWidth', lw2}};
    bmpc_add_top_figure_legend(fig, controllerStyles, ...
        {'$P_{\rm H}$', '$P_2$', '$\widehat P_2$'}, ...
        [0.32 0.950 0.36 0.040], 'latex');
    set(findall(fig, '-property', 'FontSize'), 'FontSize', plotStyle.fontSize);
    set(findall(fig, 'Type', 'Legend'), 'FontSize', plotStyle.legendFontSize);
    set(findall(fig, 'Type', 'Axes'), 'FontSize', plotStyle.fontSize - 2);

    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    mysaveplot(fig, fullfile(outputDir, 'stability'), figSize);
end

function apply_phase_limits(ax, data)
    data = data(:, all(isfinite(data), 1));
    if isempty(data)
        return
    end
    xmin = min(data(1, :));
    xmax = max(data(1, :));
    ymin = min(data(2, :));
    ymax = max(data(2, :));
    dx = max(xmax - xmin, eps);
    dy = max(ymax - ymin, eps);
    xlim(ax, [xmin-0.08 * dx, xmax+0.08 * dx]);
    ylim(ax, [ymin-0.08 * dy, ymax+0.08 * dy]);
end

function apply_series_limits(ax, series, extraValues)
    % Collect every plotted series as a single column vector.  In MATLAB,
    % linear indexing of a row-vector can preserve the row orientation;
    % concatenating that result with column-valued reference levels then
    % raises a dimension-mismatch error.  Explicitly vectorize first.
    values = zeros(0, 1);
    for i = 1:numel(series)
        s = series{i};
        s = s(:);
        values = [values; s(isfinite(s))]; %#ok<AGROW>
    end
    extraValues = extraValues(:);
    values = [values; extraValues(isfinite(extraValues))];
    if isempty(values)
        return
    end
    lo = min(values);
    hi = max(values);
    span = hi - lo;
    if span <= 100 * eps(max(1, max(abs(values))))
        span = max(1, abs(hi));
    end
    margin = 0.08 * span;
    ylim(ax, [lo-margin, hi+3 * margin]);
end

function polish_axis(ax)
    grid(ax, 'on');
    box(ax, 'on');
    ax.Layer = 'top';
    ax.LineWidth = 0.75;
    if isprop(ax, 'GridAlpha');
        ax.GridAlpha = 0.12;
    end
    if isprop(ax, 'MinorGridAlpha');
        ax.MinorGridAlpha = 0.10;
    end
end

function reserve_top_band(tl, fraction)
    %RESERVE_TOP_BAND Leave room for a figure-level common legend.
    if isprop(tl, 'OuterPosition')
        tl.OuterPosition = [0 0 1 1-fraction];
    end
end

function add_panel_tag(ax, tag)
    %ADD_PANEL_TAG Place a compact panel identifier inside the upper-left corner.
    text(ax, 0.018, 0.99, tag, 'Units', 'normalized', ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
        'Interpreter', 'none', 'FontWeight', 'bold', 'FontSize', 12, ...
        'BackgroundColor', 'w', 'Margin', 0.3, 'Clipping', 'on', ...
        'Color', [0.10 0.10 0.10], 'FontName', 'Times New Roman');
end
