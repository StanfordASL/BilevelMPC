function [ok, primal, stationarity] = bmpc_qp_unconstrained_check( ...
        H, f, A, b, z, primalTol, stationarityTol)
    %BMPC_QP_UNCONSTRAINED_CHECK Certify an unconstrained minimizer of a QP.
    % min_z 0.5*z'*H*z+f'*z, subject to A*z<=b, H>0.
    % A primal-feasible point with zero gradient is the unique QP optimum.
    % Evaluate physical constraint and stationarity residuals with tolerances.
    f = f(:);
    z = z(:);
    b = b(:);
    primal = Inf;
    stationarity = Inf;
    ok = false;
    % Prepared H and A are checked through finite residuals at evaluation.
    if ~all(isfinite([z; f; b]))
        return;
    end
    Hz = H * z;
    primal = max([0; A * z-b]);
    stationarity = norm(Hz + f, inf) / max([1, norm(Hz, inf), norm(f, inf)]);
    ok = isfinite(primal) && isfinite(stationarity) && ...
        primal <= primalTol && stationarity <= stationarityTol;
end
