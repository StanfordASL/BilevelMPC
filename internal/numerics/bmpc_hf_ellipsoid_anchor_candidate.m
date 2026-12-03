function [a, used] = bmpc_hf_ellipsoid_anchor_candidate(d, cache, x, p2, cap, capTol)
    %BMPC_ELLIPSOID_ANCHOR_CANDIDATE Reduced-coordinate MEX feasibility search.
    % The rowmajor paired-normal central-cut kernel uses the same
    % physical input-box enclosing ellipsoid and independent acceptance checks.
    % Exact opposite-normal products are shared without changing cut selection.
    % The final candidate must pass the original physical acceptance checks.
    % The MEX is only a feasibility-search candidate generator. Its result
    % is not an independent optimality proof for the joint anchor objective.
    % The MEX proposes xi; the ORIGINAL lower QP KKT, linear constraints, and
    % Lyapunov cap are rechecked in MATLAB before accepting its candidate.
    % Failure returns used=false, allowing the certified joint-QP fallback.
    a = [];
    used = false;
    if ~isstruct(p2) || ~isfield(p2, 'accepted') || ~p2.accepted || ...
            ~isfield(p2, 'z') || numel(p2.z) ~= d.r || ...
            ~all(isfinite([x(:); p2.z(:); cap; capTol])) || capTol < 0
        return;
    end

    %% Online candidate generation around the nominal P2M input
    % The nominal reduced solution seeds the ellipsoid center; this does NOT
    % cause a second P2M solve inside the MEX.
    core = d.core;
    o = d.options;
    x = x(:);
    xi0 = p2.z(:);
    rhs = [core.lower.b0; core.upper.b0] - d.Exr * x;
    if max([0; d.Ar * xi0-rhs]) > o.LinearTolerance
        return;
    end
    U0 = d.DL * x + d.T * xi0;
    % Proven input-box enclosure centered at nominal xi0. For every U=DL*x+T*xi
    % obeying the physical input box, |T*(xi-xi0)|<=dj componentwise and hence
    % (xi-xi0)'*T'*diag(1./dj.^2)*T*(xi-xi0)<=q. The ellipsoid with
    % Q0=q*inv(T'*diag(1./dj.^2)*T) therefore contains ALL such inputs.
    % Do not shrink it heuristically: doing so can exclude a feasible anchor.
    % Canonical U is the physical input. There is no Dv*x shift.
    lo = cache.lower;
    hi = cache.upper;
    dj = max(U0 - lo, hi - U0);
    if any(dj <= 1e-12) || any(~isfinite(dj))
        return;
    end
    H = d.T' * (bsxfun(@times, d.T, 1 ./ dj .^ 2));
    H = (H + H') / 2;
    [R, flag] = chol(H);
    if flag ~= 0
        return;
    end
    Q0 = (1.00001 ^ 2) * d.q * (R \ (R' \ eye(d.r)));
    Q0 = (Q0 + Q0') / 2;
    if any(~isfinite(Q0(:)))
        return;
    end
    try
        [xi, stats] = bmpc_guarded_ellipsoid_rowmajor_mex( ...
            d.Ar, rhs, cache.rowNorm, d.F, d.Ax * x, ...
            cache.map.pieces, cache.P0, xi0, Q0, cap, capTol, ...
            o.LinearTolerance, o.ValueMapTolerance, o.EllipsoidMaxIterations, ...
            0, 0, cache.pairIndex);
    catch
        return;  % Native failure cannot bypass the certified joint QP.
    end
    if numel(stats) < 10 || stats(1) ~= 1 || numel(xi) ~= d.r || any(~isfinite(xi))
        return;
    end
    U = d.DL * x + d.T * xi;
    y = core.plant.A * x + core.plant.B * core.plant.E0 * U;

    %% Independent original-model postcheck (cannot be delegated to MEX)
    % Evaluate the successor explicit witness under the selected KKT policy.
    % Both policies retain physical feasibility/cost checks below. The actual
    % applied tracking MPC is always KKT checked in bmpc_hf_step.
    e = bmpc_value_explicit_witness(d, cache.map, y);
    if ~e.accepted
        return;
    end
    % Endpoint already evaluates this exact witness physically. Do not roll
    % it out a second time; original inequality and cap checks remain below.
    W = e.W;
    J = e.value;
    Y = e.Y;
    if any(~isfinite([U; y; W; J; Y(:)]))
        return;
    end
    upper = max([0; [core.lower.A; core.upper.A] * U+(-[core.lower.Bx; core.upper.Bx]) * x-[core.lower.b0; core.upper.b0]]);
    lower = max([0; core.lower.A * W+(-core.lower.Bx) * y-core.lower.b0]);
    policy = max([0; d.GW * W+d.EW * y-d.hW]);
    joint = max([0; d.AF * [xi; W]+d.EF * x-d.bF]);
    if upper > o.LinearTolerance || lower > o.LinearTolerance || ...
            policy > o.LinearTolerance || joint > o.LinearTolerance || ...
            J > cap + capTol
        return;
    end
    a = struct('z', [xi; W], 'xi', xi, 'U', U, 'W', W, 'y', y, 'Y', Y, ...
        'mu', [], 'value', J, 'status', stats(1), 'iterations', stats(2), ...
        'optimal', false, 'feasibilityCertified', true, ...
        'kkt', struct('primal', max([upper; lower; policy; joint]), ...
        'dual', e.kkt.dual, 'stationarity', e.kkt.stationarity, ...
        'complementarity', e.kkt.complementarity), ...
        'dynamicsResidual', norm(y - d.Ax * x - d.F * xi, inf), ...
        'source', 'ellipsoid_mex');
    used = true;
end
