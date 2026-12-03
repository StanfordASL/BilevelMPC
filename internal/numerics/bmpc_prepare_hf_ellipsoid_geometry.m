function geometry = bmpc_prepare_hf_ellipsoid_geometry(d, map)
    %BMPC_PREPARE_HF_ELLIPSOID_GEOMETRY Offline construction for native cuts.
    % Verify the native kernel's input-basis assumptions, ensure that the
    % exact local explicit map exists, prepare the MEX once, and cache the
    % guaranteed input-box enclosure / paired-normal geometry.
    % This operation is not part of any online control-step timing.
    % Model-matched explicit map loaded by BmpcService_HF_AnchorSolver. Online postchecks
    % enforce the selected KKT trust policy; physical checks remain mandatory.
    m = d.core.dimensions.m;
    physicalE0 = [eye(m), zeros(m, d.q-m)];
    if d.r < 1 || d.q < d.r || d.core.dimensions.n < 1 || ...
            ~strcmp(d.core.schema, 'BMPC-CanonicalCore-v2') || ...
            ~isequal(d.core.plant.E0, physicalE0) || ...
            isfield(d.core.prediction, 'Tv') || isfield(d.core.prediction, 'Dv') || ...
            norm(d.T' * d.T - eye(d.r), 'fro') > 1e-7
        error('BMPC:Ellipsoid:Geometry', ...
            'Native ellipsoid requires a nonempty orthonormal input basis and identity model-input coordinates.');
    end
    if ~isstruct(map) || ~isfield(map, 'pieces') || isempty(map.pieces)
        error('BMPC:Ellipsoid:Map', 'Nonempty local lower-value map required.');
    end
    % Build the sole supported production MEX if needed.
    name = 'bmpc_guarded_ellipsoid_rowmajor_mex';
    if exist(name, 'file') ~= 3
        fprintf('[Ellipsoid] Compiling missing MEX: %s\n', name);
        build_rowmajor_ellipsoid_mex();
        rehash;
        if exist(name, 'file') ~= 3
            error('BMPC:Ellipsoid:MissingMEX', ...
                'MEX %s could not be built. Configure mex -setup C.', name);
        end
    end
    low = repmat(d.core.inputBounds.min(:), d.core.dimensions.N, 1);
    high = repmat(d.core.inputBounds.max(:), d.core.dimensions.N, 1);
    if any(high <= low)
        error('BMPC:Ellipsoid:Bounds', 'Invalid input bounds.');
    end
    P0 = d.core.lowerValue.modifiedLowerY - d.core.lower.Cx' * (d.core.lower.H \ d.core.lower.Cx);
    P0 = (P0 + P0') / 2;
    pairIndex = bmpc_opposite_normal_pairs(d.Ar);
    fprintf('[Ellipsoid] %d constraint rows, %d opposite pairs, %d dot products.\n', ...
        size(d.Ar, 1), nnz(pairIndex), size(d.Ar, 1) - nnz(pairIndex));
    geometry = struct('map', map, 'P0', P0, 'lower', low, 'upper', high, ...
        'pairIndex', pairIndex, ...
        'rowNorm', max(1, sqrt(sum(d.Ar .^ 2, 2))));
end

function pairIndex = bmpc_opposite_normal_pairs(A)
    %BMPC_OPPOSITE_NORMAL_PAIRS Identify EXACT negated rows once, offline.
    % Output is 1-based earlier row index, or 0 for an independently evaluated
    % row. Exact entrywise equality is required: this cannot perturb cuts by
    % pairing approximately symmetric normals. First representative wins.
    m = size(A, 1);
    pairIndex = zeros(m, 1);
    for i = 2:m
        % Only use original representatives to avoid chained negations.
        reps = find(pairIndex(1:i - 1) == 0);
        v = find(all(A(reps, :) == -A(i, :), 2), 1, 'first');
        if ~isempty(v)
            pairIndex(i) = reps(v);
        end
    end
end
