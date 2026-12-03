function result = QuadrotorComparison(result, problem, settings, certificate)
    %QUADROTORCOMPARISON Compare closed-loop cost, constraints, and convergence.
    % Summarize completed PH, P2, P2M, and P2hfM physical trajectories.

    %% 1. Read completed four-policy physical trajectories
    options = settings.Experiment;
    required = {'PH', 'P2', 'P2M', 'P2hfM'};
    assert(strcmp(result.exampleKind, 'quadrotor') && all(ismember(required, result.methods)), ...
    'BMPC:CommonPaperMethods', 'All four Quadrotor policies are required.');
    P = double(certificate.P);
    assert(isequal(size(P), [12 12]) && norm(P - P', 'fro') < 1e-7 && all(isfinite(P(:))), ...
        'BMPC:CommonPaperCertificate', 'Invalid certificate matrix.');
    chol((P + P') / 2); % fail closed on an invalid local quadratic value

    %% 2. Reuse the common trial metrics and read final-only physical diagnostics
    % Only the last deterministic physical trajectory is used for the paper
    % performance plot; trials 2:11 remain available for the timing summary.
    steps = result.steps;
    durations = zeros(numel(required), 1);
    finalValues = zeros(numel(required), 1);
    for i = 1:numel(required)
        method = required{i};
        samples = result.runs.(method);
        r = samples{end};
        durations(i) = r.T(end);
        finalValues(i) = r.FinalValue;
    end
    % BilevelMPCTrials.summary already owns the observed per-policy metrics.
    % Only final clock time and final value are absent from that summary;
    % obtain them from the same last physical run used for Fig. 7.
    [found, order] = ismember(string(required(:)), string(result.summary.Method));
    perf = result.summary(order, {'Method', 'Steps', 'Completed', 'Jreal', 'FinalNorm', ...
        'MaxPositionViolation', 'CertificateEntry_s', 'DecayViolations'});
    perf.Duration_s = durations;
    perf.FinalValue = finalValues;
    perf = movevars(perf, 'Duration_s', 'After', 'Completed');

    %% 3. Report performance and the common trial schedule
    % A paper-style report is not automatically a paper-valid timing sample.
    % The common paper timing protocol requires 11 trials (first discarded).
    protocol = steps == 200 && options.Trials == 11 && options.WarmupTrials == 1;
    publication = struct('Performance', perf, ...
        'ProtocolMatchesPaperSchedule', logical(protocol), ...
        'TimingUsesCommonFeedback', true, ...
        'FigureFile', '', 'OutputDir', settings.OutputDir);

    %% 4. Export the performance CSV (no feedback measurements here)
    if ~exist(settings.OutputDir, 'dir')
        mkdir(settings.OutputDir);
    end
    writetable(perf, fullfile(settings.OutputDir, 'quadrotor_common_performance.csv'));

    %% 5. Generate the four-panel figure only when explicitly requested
    % Plot the physical states and inputs from the completed trials.
    publication.FigureFile = bmpc_plot_paper_quadrotor(result, problem, settings, P);

    result.publication = publication;
    fprintf(['[CommonPaper] PASS: %d steps, four-policy figure schema and ', ...
    'performance CSV; paper schedule=%d.\n'], steps, protocol);
end

function figureFile = bmpc_plot_paper_quadrotor(result, problem, settings, P)
    %BMPC_PLOT_PAPER_QUADROTOR Render Fig. 7 from the actual four-policy trial records.
    % Plot the completed physical trajectories of the four control laws.
    % All figure style, local value-set projection and file writing are postprocess.
    style = struct('figSize', [7.16, 6], 'fontSize', 15, ...
        'legendFontSize', 15, 'lineWidth', .75, ...
        'emphasisLineWidth', 1, 'markerSize', 6, 'smallMarkerSize', 4);
    visibility = char(settings.Experiment.Visible);
    methods = {'PH', 'P2', 'P2M', 'P2hfM'};
    traces = cell(size(methods));
    for k = 1:numel(methods)
        samples = result.runs.(methods{k});
        traces{k} = samples{end}; % Same final physical trial used for the paper's Fig. 7.
    end
    gamma = settings.Decrease.Gamma;
    limits = plot_position_limits(problem.upper.constraints.stage);
    hasShading = all(isfinite(limits));

    cH = [0 0 0];
    sH = '--';
    c2 = [0 0 1];
    s2 = '-.';
    c2M = [0 0.5 0];
    s2M = '-';
    c2Mh = [1 0 0];
    s2Mh = '.';
    cFU = [0.85 1 0.85];
    skp = 5;
    lw = style.lineWidth * 1;
    lw2 = style.emphasisLineWidth * 1.5;
    LW = [lw, lw, lw2, lw2];
    colors = [cH; c2; c2M; c2Mh];
    lineStyles = {sH; s2; s2M; s2Mh};

    stopTime = max(cellfun(@(q) q.T(end), traces));

    fig = figure('Color', 'w', 'Units', 'inches', ...
        'Position', [1 1 style.figSize], 'PaperPositionMode', 'auto', ...
        'Visible', visibility);
    tl = tiledlayout(fig, 3, 2, 'Padding', 'tight', 'TileSpacing', 'compact');
    reserve_top_band(tl, 0.07);

    % (a)
    axA = nexttile(tl, 1, [3 1]);
    hold(axA, 'on');
    xrange = [-0.6 0.2];
    yrange = [-1.5 0.1];
    if hasShading
        patch(axA, [xrange(1), xrange(1), limits(1), limits(1)], ...
            [limits(2), yrange(1), yrange(1), limits(2)], ...
            cFU, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    h = gobjects(1, 4);
    for k = 1:4
        q = traces{k};
        h(k) = plot(axA, q.X(4, :), q.X(6, :), lineStyles{k}, 'Color', colors(k, :), 'LineWidth', LW(k), 'MarkerSize', 10);
    end
    plot(axA, q.X(4, 1), q.X(6, 1), 'ko', 'LineWidth', lw2);
    plot(axA, 0, 0, 'ro', 'MarkerSize', 5, 'LineWidth', lw2);
    axis(axA, 'equal');
    xlabel(axA, '$p_x$ [m]');
    ylabel(axA, '$p_z$ [m]');
    xlim(xrange);
    ylim(yrange);
    xticks(-2:0.2:2);
    yticks(-2:0.2:2);

    text(axA, q.X(4, 1), q.X(6, 1) + 0.01, '$p_0$', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Interpreter', 'latex', ...
        'FontWeight', 'bold', 'FontSize', 12, 'Color', [.1 .1 .1], ...
        'Margin', .1, 'Clipping', 'on');

    S = (2 * gamma * (P \ eye(size(P))));
    S = S([4, 6], [4, 6]);
    S = (S + S') / 2;
    Z = chol(S, 'lower') * [cos(linspace(0, 2 * pi, 360)); sin(linspace(0, 2 * pi, 360))];
    setLabelPos = [-0.2, Z(2, 215)];
    line(axA, [Z(1, 215), setLabelPos(1)+0.01], [Z(2, 215), setLabelPos(2)], ...
        'Color', [0.7 0 0.7], 'LineWidth', lw, 'HandleVisibility', 'off');
    plot(axA, Z(1, :), Z(2, :), '-', 'LineWidth', lw, 'Color', [0.7 0 0.7]);
    text(axA, setLabelPos(1), setLabelPos(2), ...
        '${\rm proj} {\mathcal X}_{\rm L}^{\rm lv}(\gamma)$', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Interpreter', 'latex', ...
        'FontWeight', 'bold', 'FontSize', 12, 'Color', [0.7 0 0.7], ...
        'Margin', .1, 'Clipping', 'on');

    % (b)
    axB = nexttile(tl, 2);
    hold(axB, 'on');
    yrange = [-0.2 0.2];
    if hasShading
        patch(axB, [0, 0, stopTime, stopTime], ...
            [limits(1), yrange(1), yrange(1), limits(1)], ...
            cFU, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    for k = 1:4
        q = traces{k};
        q.T = q.T(1:skp:end);
        q.X = q.X(:, 1:skp:end);
        plot(axB, q.T, q.X(4, :), lineStyles{k}, 'Color', colors(k, :), 'LineWidth', LW(k), 'MarkerSize', 10);
    end
    xticklabels('');
    yticks(-0.8:0.2:0.4);
    xlim(axB, [0 stopTime]);
    ylim(axB, yrange);
    ylabel(axB, '$p_x$ [m]');

    % (c)
    axC = nexttile(tl, 4);
    hold(axC, 'on');
    yrange = [-0.2 0.2];
    if hasShading
        patch(axC, [0, 0, stopTime, stopTime], ...
            [limits(2), yrange(1), yrange(1), limits(2)], ...
            cFU, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    for k = 1:4
        q = traces{k};
        q.T = q.T(1:skp:end);
        q.X = q.X(:, 1:skp:end);
        plot(axC, q.T, q.X(6, :), lineStyles{k}, 'Color', colors(k, :), 'LineWidth', LW(k), 'MarkerSize', 10);
    end
    xticklabels('');
    yticks(-0.8:0.2:0.4);
    xlim(axC, [0 stopTime]);
    ylim(axC, yrange);
    ylabel(axC, '$p_z$ [m]');

    % (d)
    axD = nexttile(tl, 6);
    hold(axD, 'on');
    floorValue = 1e-6;
    maxShown = 1;
    for k = 1:4
        q = traces{k};
        q.T = q.T(1:skp:end);
        rel = q.V(1:skp:end);
        rel = rel(:).';
        maxShown = max(maxShown, max(rel));
        plot(axD, q.T, max(rel, floorValue), lineStyles{k}, 'Color', colors(k, :), 'LineWidth', LW(k), 'MarkerSize', 10);
    end
    set(axD, 'YScale', 'log');
    if gamma >= floorValue
        entrance = traces{4}.CertificateEntry_s;
        yline(axD, gamma, '-', 'LineWidth', lw, 'Color', [0.7 0 0.7]);
        xline(axD, entrance, '-', 'LineWidth', lw, 'Color', [0.7 0 0.7]);
        text(axD, -0.6, gamma, '$\gamma$', ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Interpreter', 'latex', ...
            'FontWeight', 'bold', 'FontSize', 12, 'Color', [0.7 0 0.7]);
        text(axD, entrance, floorValue / 1.7, sprintf('%.1f', entrance), ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'Interpreter', 'latex', ...
            'FontWeight', 'bold', 'FontSize', 12, 'Color', [0.7 0 0.7]);
    end
    xlim(axD, [0 stopTime]);
    ylim(axD, [floorValue, max(1000, 1.05 * maxShown)]);
    yticks(10 .^ (-6:6:3));
    xlabel(axD, 'Time [s]');
    ylabel(axD, '$V_{\rm L}(x)$');

    % Match toy styling. Panel identifiers sit INSIDE the axes at upper left.
    axs = [axA axB axC axD];
    for k = 1:numel(axs)
        a = axs(k);
        grid(a, 'on');
        a.Layer = 'top';
        a.Box = 'on';
        set([a.XLabel a.YLabel], 'Interpreter', 'latex', 'FontSize', style.fontSize);
        text(a, .018, .995, sprintf('(%c)', 'a'+k - 1), ...
            'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'top', 'Interpreter', 'none', ...
            'FontWeight', 'bold', 'FontSize', 12, 'Color', [.1 .1 .1], ...
            'FontName', 'Times New Roman', 'Margin', .1, 'Clipping', 'on');
    end

    controllerStyles = {
    {sH  , 'Color', cH  , 'LineWidth', lw}, ...
        {s2  , 'Color', c2  , 'LineWidth', lw}, ...
        {s2M', 'Color', c2M , 'LineWidth', lw2}, ...
        {s2Mh, 'Color', c2Mh, 'LineWidth', lw2, 'MarkerSize', 15}, ...
        {'-' , 'Color', cFU , 'LineWidth', lw2 * 8}};
    legendNames = {'$P_{\rm H}$', '$P_2$', '$P_2^M$', '$\widehat{P}_2^M$', 'Feasible'};
    if ~hasShading
        controllerStyles = controllerStyles(1:4);
        legendNames = legendNames(1:4);
    end
    bmpc_add_top_figure_legend(fig, controllerStyles, legendNames, ...
        [0.32 0.950 0.36 0.040], 'latex');

    set(findall(fig, '-property', 'FontSize'), 'FontSize', style.fontSize);
    set(findall(fig, 'Type', 'Legend'), 'FontSize', style.legendFontSize);
    set(findall(fig, 'Type', 'Axes'), 'FontSize', style.fontSize - 2);

    base = fullfile(settings.OutputDir, 'quadrotor_common_N20_4panel');
    set(fig, 'PaperPosition', [0 0 style.figSize], 'PaperSize', style.figSize);
    fig.Renderer = 'painters';
    saveas(fig, [base, '.pdf'], 'pdf');
    saveas(fig, [base, '.fig'], 'fig');
    exportgraphics(fig, [base, '.png'], 'Resolution', 300);
    figureFile = [base, '.pdf'];
    if strcmpi(visibility, 'off')
        close(fig);
    end
end

function reserve_top_band(tl, fraction)
    %RESERVE_TOP_BAND Leave room for a figure-level common legend.
    if isprop(tl, 'OuterPosition')
        tl.OuterPosition = [0 0 1 1-fraction];
    end
end

function limits = plot_position_limits(stage)
    % The four-panel figure only shades the p_x/p_z upper halfspaces when they
    % are the actual two configured upper rows; otherwise omit the shading.
    limits = [NaN NaN];
    if size(stage.Cx, 1) ~= 2 || size(stage.Cx, 2) ~= 12 || numel(stage.c) ~= 2
        return;
    end
    E = eye(12);
    Cx = double(stage.Cx);
    if norm(Cx - [E(4, :); E(6, :)], 'fro') < 1e-12
        limits = double(stage.c(:).');
    elseif norm(Cx - [E(6, :); E(4, :)], 'fro') < 1e-12
        limits = double(stage.c([2 1]).');
    end
end
