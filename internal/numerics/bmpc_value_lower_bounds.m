function v = bmpc_value_lower_bounds(d, x)
    %BMPC_VALUE_LOWER_BOUNDS Evaluate the lower-level value at state x.
    % Call the canonical original lower QP directly, not through a forwarding
    % owner method; current and endpoint fallback share the same solver model.
    % The dual lower bound is computed for the condensed lower QP:
    % g(mu) = primal_cost - mu'*slack - 0.5*residual'*(H\residual).
    % For mu>=0 this is a valid lower bound in exact arithmetic; the numerical
    % roundoff allowance follows double-precision arithmetic.
    core = d.core;
    a = bmpc_value_lower_solve(d, x);
    v = a;
    v.z = a.W;  % Preserve the numerical QP decision-vector alias.
    v.upper = a.value;
    v.lower = NaN;
    v.dualGap = NaN;
    v.roundoffAllowance = NaN;
    if ~a.accepted
        v.accepted = false;
        return;
    end
    % G_L*W <= b_L0 + B_Lx*x in deviation coordinates.
    lowerQP = core.lower;
    W = a.W;
    mu = max(0, a.mu);
    f = lowerQP.Cx * x;
    b = lowerQP.b0 + lowerQP.Bx * x;
    HW = lowerQP.H * W;
    res = HW + f + lowerQP.A' * mu;
    slack = b - lowerQP.A * W;
    R = d.lowerService.cache.cholH;
    gap = mu' * slack + 0.5 * res' * (R \ (R' \ res));
    % The original lower solve already evaluated the physical rollout.
    % Reuse it rather than integrating the trajectory a second time.
    primal = a.value;
    mag = max([abs(primal), abs(W' * HW), abs(W' * f), abs(x' * core.lowerValue.modifiedLowerY * x), realmin]);
    roundoff = 100 * eps(mag);
    low = max(0, primal - gap - roundoff);
    v.upper = primal;
    v.lower = low;
    v.dualGap = gap;
    v.roundoffAllowance = roundoff;
    v.muDualFeasible = mu;
    v.dualStationarity = norm(res, inf);
    v.accepted = a.accepted && isfinite(primal) && isfinite(low) && ...
        low <= primal + 100 * eps(max(abs(primal), realmin));
end
