function a = bmpc_value_explicit_witness(d, map, y)
    %BMPC_VALUE_EXPLICIT_WITNESS Prepared explicit map with physical lower-QP witness.
    % Offline affine KKT coefficients are verified before feedback. Online work
    % checks native region membership, finite Witness and physical rollout, but
    % deliberately does not repeat numerical dual/KKT certification. The owner
    % performs the original constrained lower QP on an uncovered result.

    %% 1. Validate the current physical state.
    y = y(:);
    if numel(y) ~= d.core.dimensions.n || any(~isfinite(y))
        a = struct('accepted', false, 'source', 'explicit_uncovered', ...
            'kktChecked', false);
        return;
    end

    %% 2. First-hit search, physical Witness and value acceptance.
    % Do not stop at a region whose Witness or value is numerically invalid:
    % restart from the following region while preserving prepared ordering.
    pm = map.mexPacked;
    next = 1;
    K = numel(map.pieces);
    while next <= K
        [k, W] = bmpc_explicit_first_hit_mex( ...
            pm.A, pm.b, pm.start, pm.count, pm.Wgain, pm.Woffset, ...
            y, d.options.ValueMapTolerance, double(next));
        if isempty(k)
            break;
        end
        if numel(W) ~= d.q || any(~isfinite(W))
            next = k + 1;
            continue;
        end
        [J, Y] = bmpc_hf_witness_cost(d, W, y);
        p = map.pieces(k);
        Jpiece = 0.5 * y' * p.Qvalue * y + p.pvalue(:)' * y + p.cvalue;
        if ~all(isfinite([W; Y(:); J; Jpiece]))
            next = k + 1;
            continue;
        end
        allowance = 100 * eps(max([abs(J), abs(Jpiece), realmin]));
        low = max(0, min(J, Jpiece) - allowance);
        kkt = struct('checked', false, 'primal', NaN, 'dual', NaN, ...
            'stationarity', NaN, 'complementarity', NaN);
        a = struct('accepted', true, 'optimal', true, 'kktChecked', false, ...
            'W', W, 'z', W, 'y', y, 'Y', Y, 'mu', [], ...
            'value', J, 'upper', J, 'lower', low, ...
            'source', 'explicit_offline_kkt_trusted', ...
            'quadprogCalled', false, 'quadprogAccepted', false, ...
            'status', 0, 'iterations', 0, 'kkt', kkt, ...
            'dynamicsResidual', 0, 'dualGap', NaN, 'roundoffAllowance', allowance, ...
            'muDualFeasible', [], 'dualStationarity', NaN, ...
            'explicitPiece', k);
        return;
    end

    %% 3. Uncovered: signal the owner to use the original constrained lower QP.
    a = struct('accepted', false, 'source', 'explicit_uncovered', ...
        'kktChecked', false);
end
