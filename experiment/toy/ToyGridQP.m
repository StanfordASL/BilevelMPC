function grid = ToyGridQP(states, matrices, PH, P2, solver)
    %TOYGRIDQP Fig. 5 grid study using exported public reduced-QP data.
    % PH/P2 provide the actual paper benchmarks. P2.reducedQP(M) supplies
    % each nominal QP; BilevelMPCOfflineQP prepares its fixed factors once.
    % Each objective difference is computed in the SAME full-P2 coordinates.

    nState = size(states, 2);
    nM = numel(matrices);
    grid = struct('compatible', false(1, nState), ...
        'valid', false(1, nState), 'activeSets', {cell(1, nState)}, ...
        'projection', NaN(nM, nState), 'gap', NaN(nM, nState), ...
        'dominance', NaN(nM, nState), 'feasible', false(nM, nState));

    %% 1. Export and prepare constant QP matrices once per subspace
    fullQP = P2.reducedQP();
    % Plot the PH response evaluated on the selected state grid.
    grid.phAvailable = false(1, nState);
    grid.phReference = NaN(size(fullQP.T, 1), nState);
    solve = cell(1, nM);
    opt = bmpc_solver_options(struct( ...
        'LinearTolerance', max(1e-8, solver.ConstraintTolerance), ...
        'KKTTolerance', max(1e-8, solver.OptimalityTolerance)));
    for i = 1:nM
        solve{i} = BilevelMPCOfflineQP(P2.reducedQP(matrices{i}), opt);
    end

    %% 2. Evaluate PH, full P2 and the blocked candidates at each state
    for j = 1:nState
        x = states(:, j);
        try
            ph = PH.upper(x);
        catch ME
            if ~BilevelMPCIsNumericalRejection(ME)
                rethrow(ME);
            end
            continue
        end
        if ~ph.accepted
            continue;
        end
        grid.phAvailable(j) = true;
        grid.phReference(:, j) = ph.ThetaStKKT(:);
        grid.activeSets{j} = ph.activeSet(:).';
        grid.compatible(j) = ph.upperFeasible;
        if ~grid.compatible(j)
            continue;
        end
        try
            full = P2.upper(x);
        catch ME
            if ~BilevelMPCIsNumericalRejection(ME)
                rethrow(ME);
            end
            continue
        end
        if ~full.accepted
            continue;
        end
        grid.valid(j) = true;
        theta = ph.ThetaStKKT;
        fullOffset = fullQP.D * x;
        fFull = fullQP.affine.f0 + fullQP.affine.Fx * x;
        zOpt = fullQP.T \ (full.U - fullOffset);
        zPH = fullQP.T \ (ph.U - fullOffset);
        for i = 1:nM
            M = matrices{i};
            grid.projection(i, j) = norm(theta - M * (M \ theta), inf);
            try
                candidate = solve{i}(x);
                if ~candidate.accepted
                    continue;
                end
                U = candidate.U;
            catch ME
                if ~BilevelMPCIsNumericalRejection(ME)
                    rethrow(ME);
                end
                continue
            end
            grid.feasible(i, j) = true;
            z = fullQP.T \ (U - fullOffset);
            grid.gap(i, j) = cost_difference(fullQP.H, fFull, z, zOpt);
            grid.dominance(i, j) = cost_difference(fullQP.H, fFull, z, zPH);
        end
    end
    if ~any(grid.valid)
        error('ToyMoveBlocking:EmptyEvaluationGrid', ...
            'No valid point remained on the evaluation grid.');
    end
end

function d = cost_difference(H, f, z, zRef)
    % State-only constants of the full-P2 objective cancel in this difference.
    dz = z - zRef;
    d = dz.' * (H * zRef + f) + 0.5 * dz.' * H * dz;
end
