function build_bmpc_hf_mex(force)
    %BUILD_BMPC_HF_MEX Ensure native first-hit and physical-witness kernels.
    %   build_bmpc_hf_mex()        % compile missing production binaries
    %   build_bmpc_hf_mex(true)    % force-rebuild both for platform validation
    % The ellipsoid anchor is built on demand by its geometry preparation.
    if nargin < 1
        force = false;
    end
    validateattributes(force, {'logical', 'numeric'}, {'scalar', 'binary'});
    root = setup_BilevelMPC();
    required = {'bmpc_explicit_first_hit_mex', 'bmpc_witness_rollout_mex'};
    for k = 1:numel(required)
        name = required{k};
        if ~force && exist(name, 'file') == 3
            continue;
        end
        mex('-R2018a', '-O', '-outdir', fullfile(root, 'internal', 'numerics'), ...
            '-output', name, fullfile(root, 'mex_source', [name, '.c']));
        rehash;
        if exist(name, 'file') ~= 3
            error('BMPC:HF:MissingMEX', 'Required HF MEX is unavailable: %s.', name);
        end
    end
end
