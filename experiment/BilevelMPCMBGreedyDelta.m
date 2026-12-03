function design = BilevelMPCMBGreedyDelta(P2, samples, user)
    %BILEVELMPCMBGREEDYDELTA Select reference directions from active constraints.
    % Begin with M1=1_N kron I_m and add candidate columns C_Theta^{-1}A_L,I'.
    % Rank candidates by feasible-state coverage, mean Delta, and LP relaxation.
    % Use the supplied P2 QP representation and sampled states for evaluation.

    %% 1. Read the prepared P2 problem and validate this offline design request.
    if nargin < 3
        user = [];
    end
    core = P2.diagnostics('core');
    [opt, X, groups] = validate_design_inputs(core, samples, user);
    N = double(core.dimensions.N);
    m = double(core.dimensions.m);
    q = N * m;
    nX = size(X, 2);

    %% 2. Use the public full-input QP for ALL physical feasibility rows.
    % The full and reduced subspace QPs share the same U=D*x+T*z offset.
    % No separate [G_L;G_U], physical RHS or D_L is reconstructed here.
    fullInputQP = P2.inputSubspaceQP(eye(q));
    fullRHS = fullInputQP.affine.b0 + fullInputQP.affine.Bx * X;
    % Evaluate each candidate with the exported P2 QP and gap certificate.
    % Verify full-dimensional feasibility of the training points; no full P2
    % optimization objective is used to compute or select these states.
    H = double(core.lower.H);
    GL = double(core.lower.A);
    o = bmpc_solver_options();
    % The QP and Delta factors are prepared once per candidate and P2 law,
    % respectively, rather than once for each training state.
    feasFull = true(1, nX);
    lpopt = optimoptions('linprog', 'Display', 'none');
    if opt.CheckFullFeasibility
        for i = 1:nX
            [~, ~, flag] = linprog(zeros(q, 1), fullInputQP.A, fullRHS(:, i), [], [], [], [], lpopt);
            feasFull(i) = flag > 0;
        end
        if any(~feasFull)
            error('BilevelMPCMBGreedyDelta:InvalidTrainingStates', ...
                ['Some selected training states are infeasible for full P2; ', ...
             'choose different samples. Bad indices: %s'], mat2str(find(~feasFull)));
        end
    end

    %% 3. Generate unique independent lower active-normal directions.
    M1 = kron(ones(N, 1), eye(m));
    Q = orth(H \ (double(core.lower.Ctheta) * M1));
    assert(size(Q, 2) == m, 'BilevelMPCMBGreedyDelta:BaseRank', 'Bad M1 rank.');
    V = H \ GL.';
    % For nonzero vectors, v and -v span the same direction. Detect exact
    % linear equivalence numerically BEFORE greedy; no heuristic pruning.
    % Each geometric direction is scored once; no intermediate files are written.
    vNorm = bsxfun(@rdivide, V, sqrt(sum(V .^ 2, 1)));
    used = false(1, size(V, 2));
    rep = zeros(1, size(V, 2));
    for i = 1:size(V, 2)
        if used(i)
            continue;
        end
        same = find(abs(vNorm(:, i).' * vNorm) >= 1 - opt.EquivalenceTol & ~used);
        if isempty(same)
            same = i;
        end
        used(same) = true;
        rep(same) = i;
    end
    reps = unique(rep, 'stable');
    if opt.Verbose
        fprintf('[MB Delta greedy] %d total normals, %d inequivalent directions.\n', ...
            size(V, 2), numel(reps));
        fprintf('[MB Delta greedy] %d states in %d groups.\n', ...
            nX, numel(unique(groups)));
    end

    %% 4. Exhaustive lexicographic search and public Delta certification.
    selected = zeros(1, opt.MaxRank - m);
    history = table();
    for rank = (m + 1:opt.MaxRank)
        tick = tic;
        nRep = numel(reps);
        nValid = zeros(nRep, 1);
        nNumericalRejected = zeros(nRep, 1);
        meanDelta = inf(nRep, 1);
        relaxMean = inf(nRep, 1);
        independent = false(nRep, 1);
        scorePerState = nan(nRep, nX);
        basisCandidates = cell(nRep, 1);
        % Score ALL geometrically independent candidate directions: no top-K
        % screening and no NNLS subsampling. Every state is evaluated.
        for j = 1:nRep
            ridx = reps(j);
            v = V(:, ridx);
            v = v - Q * (Q.' * v);
            v = v - Q * (Q.' * v);
            if norm(v) <= 1e-9 * norm(V(:, ridx))
                continue;
            end
            independent(j) = true;
            v = v / norm(v);
            Tj = [Q, v];
            basisCandidates{j} = Tj;
            % The controller itself exports the exact reduced QP coefficients;
            % this offline service prepares its fixed factors only once.
            view = P2.inputSubspaceQP(Tj);
            A = view.A;
            solve = BilevelMPCOfflineQP(view, o);
            for k = 1:nX
                x = X(:, k);
                a = solve(x);
                if ~a.accepted
                    nNumericalRejected(j) = nNumericalRejected(j) + 1;
                    continue;
                end
                U = a.U;
                % Verify the optimized PHYSICAL U against the separate full-input
                % QP rows, not only the candidate's own reduced-QP residual.
                slack = fullRHS(:, k) - fullInputQP.A * (U - fullInputQP.D * x);
                if max(-slack) > o.LinearTolerance
                    nNumericalRejected(j) = nNumericalRejected(j) + 1;
                    continue;
                end
                % Common full-P2 Proposition-3 bound with fixed factors reused.
                try
                    delta = P2.Delta(x, U);
                catch ME
                    if ~BilevelMPCIsNumericalRejection(ME)
                        rethrow(ME);
                    end
                    nNumericalRejected(j) = nNumericalRejected(j) + 1;
                    continue;
                end
                scorePerState(j, k) = delta;
            end
            ids = isfinite(scorePerState(j, :));
            nValid(j) = nnz(ids);
            if nValid(j) > 0
                meanDelta(j) = mean(scorePerState(j, ids));
            end
            % No feasible reduced QP (or none accepted): provide an LP-based
            % minimum uniform relaxation tie-break. Do not replace Delta by 0.
            if nValid(j) == 0
                etas = zeros(nX, 1);
                for k = 1:nX
                    [ys, ~, flag] = linprog([zeros(rank, 1); 1], ...
                        [A, -ones(size(A, 1), 1)], fullRHS(:, k), [], [], ...
                        [-inf(rank, 1); 0], [], lpopt);
                    if flag > 0
                        etas(k) = ys(end);
                    else
                        etas(k) = inf;
                    end
                end
                relaxMean(j) = mean(etas);
            end
        end
        % Lexicographic: coverage FIRST, then literal arithmetic mean Delta.
        key = [-nValid, meanDelta, relaxMean, double(reps(:))];
        key(~independent, 1:3) = inf;
        [~, order] = sortrows(key, [1 2 3 4]);
        best = order(1);
        assert(independent(best), 'BilevelMPCMBGreedyDelta:NoCandidates', ...
            'No independent MB directions remain.');
        picked = reps(best);
        selected(rank - m) = picked;
        Q = basisCandidates{best};
        add = table(rank, picked, nValid(best), meanDelta(best), ...
            relaxMean(best), nNumericalRejected(best), toc(tick), ...
            'VariableNames', {'Rank', 'ChosenNormal', 'Feasible', 'MeanDelta', ...
            'MeanRelaxation', 'NotAcceptedQP', 'Seconds'});
        history = [history; add]; %#ok<AGROW>
        if opt.Verbose
            fprintf('[MB Delta greedy] rank %2d: row %3d, feasible %2d/%d, mean Delta %.7g, %.1fs\n', ...
                rank, picked, nValid(best), nX, meanDelta(best), add.Seconds);
        end
    end
    design = struct('selectedRows', selected, 'history', history);
    fprintf('[MB Delta greedy] Selected rows: %s\n', mat2str(design.selectedRows));
end

function [opt, X, groups] = validate_design_inputs(core, samples, user)
    % Validate paper-experiment inputs only once, before any offline QP solve.
    % Keep these configuration checks out of the greedy selection steps.
    if isempty(user)
        user = struct();
    end
    assert(isstruct(user) && isscalar(user), ...
        'BilevelMPCMBGreedyDelta:Options', 'Expected options struct.');
    defaults = struct('Verbose', true, 'MaxRank', [], ...
        'EquivalenceTol', 1e-9, 'CheckFullFeasibility', true);
    opt = defaults;
    keys = fieldnames(user);
    for k = 1:numel(keys)
        name = keys{k};
        assert(isfield(opt, name), 'BilevelMPCMBGreedyDelta:Options', ...
            'Unknown option: %s.', name);
        opt.(name) = user.(name);
    end
    validateattributes(opt.MaxRank, {'numeric'}, ...
        {'scalar', 'integer', 'positive'});
    assert(isstruct(samples) && isscalar(samples) && ...
        all(isfield(samples, {'X', 'groups', 'times'})), ...
        'BilevelMPCMBGreedyDelta:Samples', ...
        'Supply sampled X, times and group identifiers.');
    N = double(core.dimensions.N);
    m = double(core.dimensions.m);
    assert(opt.MaxRank >= m + 1 && opt.MaxRank <= N * m, ...
        'BilevelMPCMBGreedyDelta:Rank', 'Rank must be between m+1 and N*m.');
    X = double(samples.X);
    groups = string(samples.groups);
    times = double(samples.times);
    nX = size(X, 2);
    assert(nX > 0, 'BilevelMPCMBGreedyDelta:Samples', ...
        'At least one training state is required.');
    assert(size(X, 1) == size(core.plant.A, 1) && all(isfinite(X(:))) && ...
        numel(times) == nX && numel(groups) == nX && ...
        all(isfinite(times)), ...
        'BilevelMPCMBGreedyDelta:Samples', ...
        'Training states/times/groups must be complete and consistent.');
end
