function report = bmpc_verify_explicit_offline_kkt(core, map, options)
    %BMPC_VERIFY_EXPLICIT_OFFLINE_KKT Validate affine KKT identities ONCE.
    % For an SPD parametric lower QP, an affine W(y),mu_A(y) is optimal over
    % its critical region if primal inequalities, active equalities, dual
    % nonnegativity and stationarity hold.  This verifies the *coefficients*
    % of those identities before online use, not a handful of sample states.
    % In IEEE double arithmetic the tolerance check is NOT a formal error bound.
    % Online trusted mode assumes the prepared model is immutable, regions are
    % evaluated in the same coordinates and small roundoff can be tolerated.
    assert(isstruct(map) && isfield(map, 'pieces') && isstruct(map.pieces), ...
        'BMPC:OfflineKKTProof', 'Prepared map must contain a piece array.');
    L = core.lower;
    H = L.H;
    Cx = L.Cx;
    G = L.A;
    E = -L.Bx;
    h = L.b0(:);
    Y = core.lowerValue.modifiedLowerY;
    q = size(H, 1);
    n = size(Cx, 2);
    m = numel(h);
    assert(isequal(size(H), [q q]) && isequal(size(Cx), [q n]) && ...
        isequal(size(G), [m q]) && isequal(size(E), [m n]), ...
        'BMPC:OfflineKKTProof', 'Lower-QP coefficient dimensions are inconsistent.');
    [~, pd] = chol((H + H') / 2);
    assert(pd == 0, 'BMPC:OfflineKKTProof', 'The condensed lower Hessian must be positive definite.');
    tol = max(1e-10, 0.01 * options.KKTTolerance);
    for k = 1:numel(map.pieces)
        p = map.pieces(k);
        active = double(p.active_idx(:));
        assert(all(isfinite(active)) && all(active == fix(active)) && ...
            all(active >= 1) && all(active <= m) && ...
            numel(unique(active)) == numel(active), ...
            'BMPC:OfflineKKTProof', 'Piece %d has an invalid active set.', k);
        na = numel(active);
        assert(isequal(size(p.Wgain), [q n]) && numel(p.Woffset) == q && ...
            isequal(size(p.dualGain), [na n]) && numel(p.dualOffset) == na && ...
            isequal(size(p.Aregion), [m+na n]) && numel(p.bregion) == m + na && ...
            isequal(size(p.Qvalue), [n n]) && numel(p.pvalue) == n && isscalar(p.cvalue), ...
            'BMPC:OfflineKKTProof', 'Piece %d has inconsistent affine dimensions.', k);
        Wg = p.Wgain;
        Wo = p.Woffset(:);
        Dg = p.dualGain;
        Do = p.dualOffset(:);
        Ga = G(active, :);
        Ea = E(active, :);
        ha = h(active);
        % The region is EXACTLY the original primal and dual affine KKT cone.
        regionA = [G * Wg+E; -Dg];
        regionB = [h-G * Wo; Do];
        stationGain = H * Wg + Cx + Ga' * Dg;
        stationOffset = H * Wo + Ga' * Do;
        activeGain = Ga * Wg + Ea;
        activeOffset = Ga * Wo - ha;
        Q = Y + Wg' * H * Wg + Wg' * Cx + Cx' * Wg;
        Q = 0.5 * (Q + Q');
        pv = Wg' * H * Wo + Cx' * Wo;
        cv = 0.5 * Wo' * H * Wo;
        arrays = {regionA, regionB, p.Aregion, p.bregion, stationGain, ...
            stationOffset, activeGain, activeOffset, Q, pv, cv, p.Qvalue, p.pvalue, p.cvalue};
        for i = 1:numel(arrays)
            assert(all(isfinite(arrays{i}(:))), ...
                'BMPC:OfflineKKTProof', 'Piece %d has nonfinite coefficients.', k);
        end
        ensure_identity(p.Aregion - regionA, regionA, tol, k, 'primal/dual region normals');
        ensure_identity(p.bregion(:) - regionB, regionB, tol, k, 'primal/dual region offsets');
        ensure_identity(stationGain, H * Wg + Cx, tol, k, 'stationarity gain');
        ensure_identity(stationOffset, H * Wo, tol, k, 'stationarity offset');
        ensure_identity(activeGain, Ga * Wg, tol, k, 'active primal gain');
        ensure_identity(activeOffset, ha, tol, k, 'active primal offset');
        ensure_identity(p.Qvalue - Q, Q, tol, k, 'quadratic value');
        ensure_identity(p.pvalue(:) - pv, pv, tol, k, 'linear value');
        ensure_identity(p.cvalue - cv, cv, tol, k, 'constant value');
    end
    report = struct('Passed', true, 'PieceCount', numel(map.pieces), ...
        'CoefficientTolerance', tol, 'ProvenBy', 'offline-affine-KKT-identities', ...
        'NumericalGuarantee', 'tolerance-checked; not interval-arithmetic certified');
end

function ensure_identity(delta, reference, tol, k, what)
    % Relative coefficient test, executed during preparation only.
    assert(norm(delta(:), inf) <= tol * max(1, norm(reference(:), inf)), ...
        'BMPC:OfflineKKTProof', 'Piece %d failed offline %s identity.', k, what);
end
