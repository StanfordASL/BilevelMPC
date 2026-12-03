function mysaveplot(fig, filename, figSize)
    %MYSAVEPLOT Export a figure in its intended physical size.
    %   mysaveplot(fig,'results/toy/comparison_compact',[7.16 5]);
    % Saves FIG/PDF/PNG and additionally EMF when running on Windows.
    % Used by ToyComparison, ToyMoveBlocking, and ToyStability.
    if nargin < 3 || isempty(figSize)
        figSize = fig.Position(3:4);
    end
    folder = fileparts(filename);
    if ~isempty(folder) && ~exist(folder, 'dir')
        mkdir(folder);
    end
    set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 figSize], ...
        'PaperSize', figSize);
    saveas(fig, [filename '.fig'], 'fig');
    if ispc
        saveas(fig, [filename '.emf'], 'emf');
    end
    saveas(fig, [filename '.pdf'], 'pdf');
    exportgraphics(fig, [filename '.png'], 'Resolution', 300);
end
