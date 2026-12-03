function v = bmpc_value_explicit_only(d, map, y)
    %BMPC_VALUE_EXPLICIT_ONLY Current lower value from a preparation-verified map.
    % The affine KKT/value identities have been checked OFFLINE, not certified
    % by outward-rounded online dual bounds. Only a scalar is needed here;
    % endpoint witnesses use bmpc_value_explicit_witness instead.

    %% 1. Validate the physical current state.
    y = y(:);
    if numel(y) ~= d.core.dimensions.n || any(~isfinite(y))
        v = struct('accepted', false, 'source', 'explicit_value_only_uncovered', ...
            'quadprogCalled', false);
        return;
    end

    %% 2. Search regions in their prepared order; skip invalid piece values.
    % The native first-hit kernel screens region membership and finite W.
    % An invalid quadratic value must NOT stop search at the first hit.
    pm = map.mexPacked;
    next = 1;
    K = numel(map.pieces);
    while next <= K
        [k, ~] = bmpc_explicit_first_hit_mex( ...
            pm.A, pm.b, pm.start, pm.count, pm.Wgain, pm.Woffset, ...
            y, d.options.ValueMapTolerance, double(next));
        if isempty(k)
            break;
        end
        p = map.pieces(k);
        J = 0.5 * y' * p.Qvalue * y + p.pvalue(:)' * y + p.cvalue;
        if isreal(J) && isscalar(J) && isfinite(J)
            allowance = 100 * eps(max(abs(J), realmin));
            if J >= -allowance
                high = max(0, J);
                low = max(0, J - allowance);
                v = struct('accepted', true, 'optimal', true, 'kktChecked', false, ...
                    'value', high, 'upper', high, 'lower', low, ...
                    'source', 'explicit_value_only_offline_kkt_trusted', ...
                    'explicitPiece', k, 'quadprogCalled', false, ...
                    'dualGap', NaN, 'roundoffAllowance', allowance);
                return;
            end
        end
        next = k + 1;
    end

    %% 3. No admissible piece: the owner uses the original constrained lower QP.
    v = struct('accepted', false, 'source', 'explicit_value_only_uncovered', ...
        'quadprogCalled', false);
end
