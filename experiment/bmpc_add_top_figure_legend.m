function lgd = bmpc_add_top_figure_legend(fig, styles, labels, position, interpreter)
    %BMPC_ADD_TOP_FIGURE_LEGEND Figure-level legend for Toy and quadrotor plots.
    %   lgd = bmpc_add_top_figure_legend(fig, styles, labels, position, interpreter)
    %   styles is a cell array of plot name-value/call signature cells.
    %   The dummy legend axes never replace or hide a tiled data axes.
    axLegend = axes('Parent', fig, 'Position', [0 0.93 1 0.055], ...
        'Visible', 'off', 'Color', 'none', 'HitTest', 'off', 'HandleVisibility', 'off');
    hold(axLegend, 'on');
    handles = gobjects(1, numel(styles));
    for i = 1:numel(styles)
        args = styles{i};
        handles(i) = plot(axLegend, NaN, NaN, args{:});
    end
    lgd = legend(axLegend, handles, labels, 'Interpreter', interpreter, 'Orientation', 'horizontal');
    lgd.Units = 'normalized';
    lgd.Position = position;
    if isprop(lgd, 'NumColumns');
        lgd.NumColumns = numel(labels);
    end
    if isprop(lgd, 'AutoUpdate');
        lgd.AutoUpdate = 'off';
    end
end
