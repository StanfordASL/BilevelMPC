function map = bmpc_prepare_explicit_value_map(d)
    %BMPC_PREPARE_EXPLICIT_VALUE_MAP Prepare only the trusted explicit value map.
    % Offline affine KKT/value identities are mandatory for every hf value map.
    % Pack region membership and witness reconstruction for native first-hit
    % evaluation. Offline KKT proof and the constrained-QP fallback remain separate.
    assert(isfield(d, 'valueMap') && isstruct(d.valueMap) && ...
        isfield(d.valueMap, 'pieces') && isstruct(d.valueMap.pieces), ...
        'BMPC:ValueMap:Missing', 'Prepared lower-value regions are missing.');
    map = d.valueMap;
    % The builder stores primal affine laws and active sets; reconstruct affine
    % dual coefficients ONCE, because the mandatory offline proof needs them.
    % These coefficients are never packed for online dual/KKT numerical checks.
    L = d.core.lower;
    for k = 1:numel(map.pieces)
        piece = map.pieces(k);
        active = double(piece.active_idx(:));
        if isempty(active)
            dg = zeros(0, d.core.dimensions.n);
            du = zeros(0, 1);
        else
            Ga = L.A(active, :);
            dg = Ga' \ (-(L.H * piece.Wgain + L.Cx));
            du = Ga' \ (-(L.H * piece.Woffset(:)));
        end
        map.pieces(k).dualGain = dg;
        map.pieces(k).dualOffset = du;
    end
    map.offlineKktProof = bmpc_verify_explicit_offline_kkt(d.core, map, d.options);
    map.mexPacked = pack_regions(map, d.q, d.core.dimensions.n);
end

function packed = pack_regions(map, q, n)
    K = numel(map.pieces);
    starts = zeros(1, K);
    counts = zeros(1, K);
    Acell = cell(K, 1);
    bcell = cell(K, 1);
    Wgain = zeros(q, n, K);
    Woffset = zeros(q, K);
    offset = 1;
    for k = 1:K
        piece = map.pieces(k);
        nk = size(piece.Aregion, 1);
        assert(size(piece.Aregion, 2) == n && numel(piece.bregion) == nk && ...
            isequal(size(piece.Wgain), [q, n]) && numel(piece.Woffset) == q, ...
            'BMPC:MexPacking', 'Invalid explicit piece dimensions.');
        starts(k) = offset;
        counts(k) = nk;
        offset = offset + nk;
        Acell{k} = double(piece.Aregion);
        bcell{k} = double(piece.bregion(:));
        Wgain(:, :, k) = double(piece.Wgain);
        Woffset(:, k) = double(piece.Woffset(:));
    end
    if K == 0
        tallA = zeros(0, n);
        tallB = zeros(0, 1);
    else
        tallA = vertcat(Acell{:});
        tallB = vertcat(bcell{:});
    end
    packed = struct('A', tallA, 'b', tallB, 'start', starts, 'count', counts, ...
        'Wgain', Wgain, 'Woffset', Woffset);
end
