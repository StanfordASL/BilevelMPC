function mexPath = build_rowmajor_ellipsoid_mex()
    %BUILD_ROWMAJOR_ELLIPSOID_MEX Build the default rowmajor paired-normal central-cut anchor MEX.
    root = setup_BilevelMPC();
    src = fullfile(root, 'mex_source');
    out = fullfile(root, 'internal', 'numerics');
    if ~exist(out, 'dir')
        mkdir(out);
    end
    mex('-R2018a', '-O', '-outdir', out, ...
        '-output', 'bmpc_guarded_ellipsoid_rowmajor_mex', ...
        fullfile(src, 'bmpc_guarded_ellipsoid_rowmajor_mex.c'), ...
        fullfile(src, 'bmpc_guarded_ellipsoid_rowmajor_core.c'));
    clear bmpc_guarded_ellipsoid_rowmajor_mex;
    mexPath = fullfile(out, ['bmpc_guarded_ellipsoid_rowmajor_mex.', mexext]);
    fprintf('rowmajor ellipsoid MEX: %s\n', mexPath);
end
