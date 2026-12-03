function [rows, origin] = BilevelMPCMBResolveDesign(P2, problem, mb, x0, samples, outputDir, verbose)
    %BILEVELMPCMBRESOLVEDESIGN Load matching selected normals, otherwise design and save.
    % LoadFile='' means a fresh greedy design; a specified invalid MAT is an error.
    assert(strcmp(char(mb.Kind), 'selected_normals') && ...
        strcmp(char(mb.SelectionMethod), 'feasible-first-mean-delta'), ...
        'BMPC:MBDesignMethod', 'The quadrotor study requires selected-normal greedy blocking.');
    signature = struct('problem', problem, 'MB', rmfield(mb, 'LoadFile'), 'InitialState', x0);
    loadFile = char(mb.LoadFile);
    if isempty(loadFile)
        design = BilevelMPCMBGreedyDelta(P2, samples, struct( ...
            'MaxRank', mb.DesignRank, 'Verbose', verbose));
        rows = design.selectedRows;
        origin = 'fresh_greedy';
    else
        a = load(loadFile, 'mbCache');
        assert(isfield(a, 'mbCache') && isstruct(a.mbCache) && ...
            isscalar(a.mbCache) && isfield(a.mbCache, 'signature') && ...
            isfield(a.mbCache, 'selectedRows') && ...
            isequaln(a.mbCache.signature, signature), ...
            'BMPC:MBDesignMismatch', 'Saved selected-normal design does not match problem and settings.');
        rows = a.mbCache.selectedRows;
        origin = 'loaded_mat';
    end
    rows = double(rows(:).');
    BilevelMPCMBVerifyRows(rows, P2.diagnostics('core'), mb.DesignRank);
    if isempty(loadFile)
        folder = fullfile(outputDir, 'mb_design');
        if ~isfolder(folder)
            mkdir(folder);
        end
        mbCache = struct('signature', signature, 'selectedRows', rows);
        save(fullfile(folder, 'mb_cache.mat'), 'mbCache', '-v7');
        fprintf('[MB design] Saved: %s\n', fullfile(folder, 'mb_cache.mat'));
    end
end
