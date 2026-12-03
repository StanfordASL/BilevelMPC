function value = bmpc_upper_objective(cost, x, U)
    %BMPC_UPPER_OBJECTIVE Complete upper F_U(U;x) from the paper's condensed cost.
    % The physical prediction/cost-to-QP derivation belongs to BilevelMPC.m.
    x = x(:);
    U = U(:);
    value = .5 * U.' * cost.H * U + (cost.Cx * x + cost.f0).' * U + ...
        .5 * x.' * cost.Y * x + cost.stateLinear.' * x + cost.constant;
end
