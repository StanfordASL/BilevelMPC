function status = BilevelMPCEnvironment()
    %BILEVELMPCENVIRONMENT Read-only preflight for the research-code package.
    %   status=BilevelMPCEnvironment();
    % This does NOT build MEX binaries, solve QPs or alter experiment settings.
    root = setup_BilevelMPC();
    % The paper experiments require the SQP solver for exact P2h.
    % Nominal MPC methods use a subset of these functions.
    required = {'quadprog', 'linprog', 'dare', 'fmincon'};
    available = false(size(required));
    for k = 1:numel(required)
        available(k) = exist(required{k}, 'file') ~= 0;
    end
    core = which('BilevelMPC');
    quad = which('QuadrotorExperiment');
    toy = which('ToyExperiment');
    pathOK = strcmpi(core, fullfile(root, 'BilevelMPC.m')) && ...
        strcmpi(quad, fullfile(root, 'QuadrotorExperiment.m')) && ...
        strcmpi(toy, fullfile(root, 'ToyExperiment.m'));
    phase4Names = {'bmpc_witness_rollout_mex', 'bmpc_explicit_first_hit_mex'};
    phase4Present = false(size(phase4Names));
    for k = 1:numel(phase4Names)
        phase4Present(k) = exist(phase4Names{k}, 'file') == 3;
    end
    anchorPresent = exist('bmpc_guarded_ellipsoid_rowmajor_mex', 'file') == 3;
    status = struct('Root', root, 'MATLABVersion', version, 'Computer', computer, ...
        'RequiredFunctions', {required}, 'RequiredAvailable', available, ...
        'PathOK', pathOK, 'ActiveCore', core, ...
        'Phase4MexPresent', all(phase4Present), ...
        'AnchorMexPresent', anchorPresent, ...
        'Ready', all(available) && pathOK);
    fprintf('[BilevelMPC environment] toolbox functions: %d/%d, path: %d, Phase4 MEX: %d, anchor MEX: %d.\n', ...
        nnz(available), numel(available), pathOK, ...
        status.Phase4MexPresent, status.AnchorMexPresent);
    if ~status.Ready
        fprintf('[BilevelMPC environment] NOT READY. Missing functions: %s.\n', ...
            strjoin(required(~available), ', '));
        if ~pathOK
            fprintf('[BilevelMPC environment] Check shadowed MATLAB paths with which BilevelMPC -all.\n');
        end
    end
    % MEX presence is only diagnostic. Neither buildability nor speed is tested.
end
