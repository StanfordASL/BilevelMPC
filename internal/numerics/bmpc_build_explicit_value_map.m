function [map, info] = bmpc_build_explicit_value_map(core, options)
    %BMPC_BUILD_EXPLICIT_VALUE_MAP Local explicit lower QP value map.
    %   [map,info] = bmpc_build_explicit_value_map(core,options)
    %
    % Construct local critical regions from the supplied sample states and QP.
    % Candidate values are checked against the original lower KKT conditions.
    % States outside the map use the original numerical lower QP.
    if nargin < 2 || isempty(options)
        options = struct();
    end
    opt = struct('MaxSeedQPs', 350, 'ActiveDualTol', 1e-7, ...
        'RegionTolerance', 1e-8, 'Verbose', true, 'SeedStates', [], ...
        'Equilibrium', zeros(core.dimensions.n, 1));
    names = fieldnames(options);
    for i = 1:numel(names)
        opt.(names{i}) = options.(names{i});
    end
    L = core.lower;
    n = core.dimensions.n;
    H = double(L.H);
    Cx = double(L.Cx);
    Y = double(core.lowerValue.modifiedLowerY);
    G = double(L.A);
    E = -double(L.Bx);
    h = double(L.b0(:));
    q = size(H, 1);
    H = 0.5 * (H + H');
    D0 = -(H \ Cx);
    pieces = struct('Wgain', {}, 'Woffset', {}, 'Qvalue', {}, 'pvalue', {}, ...
        'cvalue', {}, 'Aregion', {}, 'bregion', {}, 'active_idx', {});
    signatures = {};
    X = double(opt.SeedStates);
    if isempty(X)
        X = zeros(n, 0);
    end
    if size(X, 1) ~= n || any(~isfinite(X(:)))
        error('BMPC:ValueMapSeedStates', ...
            'SeedStates must contain finite n-by-K state vectors.');
    end
    % Always include the equilibrium. The stable unique ordering makes offline
    % sampling deterministic for a fixed model, initial state, and controller.
    eq = double(opt.Equilibrium(:));
    assert(numel(eq) == n && all(isfinite(eq)), ...
        'BMPC:ValueMapEquilibrium', 'Invalid equilibrium for local value map.');
    X = unique([eq, X].', 'rows', 'stable').';
    qpOptions = bmpc_solver_options();
    qpCache = bmpc_prepare_dense_qp(H, G, H, 'interior-point-convex');
    nQP = 0;
    nFailed = 0;
    for j = 1:size(X, 2)
        x = X(:, j);
        if any(~isfinite(x))
            continue;
        end
        % Region membership selects candidate active sets; online evaluation
        % separately checks the full lower-MPC KKT conditions.
        if piece_covers(x, pieces, opt.RegionTolerance)
            continue;
        end
        if nQP >= opt.MaxSeedQPs
            break;
        end
        nQP = nQP + 1;
        solution = bmpc_dense_qp(qpCache, Cx * x, h - E * x, qpOptions);
        if ~solution.accepted
            nFailed = nFailed + 1;
            continue;
        end
        W = solution.z;
        dual = solution.mu;
        slack = h - E * x - G * W;
        % Interior-point multipliers alone can mark strictly slack rows active.
        % State-only rows (G=0) restrict region membership but never the input optimizer.
        eligible = (slack <= 1e-7) & any(G ~= 0, 2);
        active = find(eligible & dual > opt.ActiveDualTol * max(1, max(dual)));
        [pieces, signatures] = try_add(active, pieces, signatures);
        if ~piece_covers(x, pieces, 1e-7)
            % Near a degenerate boundary, include genuinely tight, weak-dual rows.
            tight = find(eligible & dual > 1e-10);
            [pieces, signatures] = try_add(tight, pieces, signatures);
        end
    end
    map = struct('pieces', pieces);
    info = struct('Pieces', numel(pieces), ...
        'SampledStates', size(X, 2), 'QPCalls', nQP, 'QPFailures', nFailed, ...
        'CoverageFraction', mean(arrayfun(@(j)piece_covers(X(:, j), pieces, 1e-8), 1:size(X, 2))));
    if opt.Verbose
        fprintf('[ValueMap] %d critical regions, %d seeds, %d QPs, coverage %.1f%% (local; online KKT policy recorded separately).\n', ...
            info.Pieces, info.SampledStates, info.QPCalls, 100 * info.CoverageFraction);
    end

    function [ps, seen] = try_add(active, ps, seen)
        active = unique(active(:).');
        if any(active < 1 | active > size(G, 1)) || numel(active) > q
            return;
        end
        signature = sprintf('%d,', active);
        if any(strcmp(seen, signature))
            return;
        end
        seen{end + 1} = signature; %#ok<AGROW>
        if isempty(active)
            Wg = D0;
            Wo = zeros(q, 1);
            Areg = G * Wg + E;
            breg = h;
        else
            Ga = G(active, :);
            Ea = E(active, :);
            ha = h(active);
            Va = H \ Ga';
            S = Ga * Va;
            if rcond(S) < 1e-11
                return;
            end
            dualGain = S \ (Ga * D0 + Ea);
            dualOffset = -(S \ ha);
            Wg = D0 - Va * dualGain;
            Wo = -Va * dualOffset;
            Areg = [G * Wg+E; -dualGain];
            breg = [h-G * Wo; dualOffset];
        end
        Qv = Y + Wg' * H * Wg + Wg' * Cx + Cx' * Wg;
        Qv = .5 * (Qv + Qv');
        pv = Wg' * H * Wo + Cx' * Wo;
        cv = .5 * Wo' * H * Wo;
        ps(end + 1) = struct('Wgain', Wg, 'Woffset', Wo, 'Qvalue', Qv, ...
            'pvalue', pv, 'cvalue', cv, 'Aregion', Areg, ...
            'bregion', breg, 'active_idx', int32(active));
    end
end

function covered = piece_covers(x, pcs, tol)
    covered = false;
    for i = 1:numel(pcs)
        if max(pcs(i).Aregion * x - pcs(i).bregion(:)) <= tol
            covered = true;
            return;
        end
    end
end
