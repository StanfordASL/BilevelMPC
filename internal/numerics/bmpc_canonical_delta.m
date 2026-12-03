function [delta, details] = bmpc_canonical_delta(core, U, x, epsilon, prepared)
    %BMPC_CANONICAL_DELTA Upper convex-QP a posteriori gap in original U space.
    % For active/near-active original inequalities, minimize
    %   .5||H^{-1/2}(grad + A_I'*mu)||^2 + slack_I'*mu
    % over mu>=0. A finite nonnegative bound follows
    % from the strong convexity of the nominal full P2 objective.
    % This is NOT a stability or bilevel optimality certificate.
    assert(isscalar(epsilon) && isnumeric(epsilon) && isreal(epsilon) && ...
        isfinite(epsilon) && epsilon >= 0, 'BMPC:DeltaEpsilon', 'Invalid epsilon.');
    d = core.dimensions;
    x = x(:);
    U = U(:);
    assert(numel(x) == d.n && numel(U) == d.nU && all(isfinite([x; U])), ...
        'BMPC:DeltaDimensions', 'Invalid candidate dimensions.');
    c = core.upper;
    L = core.lower;
    G = [L.A; c.A];
    b0 = [L.b0; c.b0];
    Bx = [L.Bx; c.Bx];
    H = .5 * (c.H + c.H.');
    grad = H * U + c.Cx * x + c.f0;
    slack = b0 + Bx * x - G * U;
    feasTol = 1e-6 * max(1, norm(b0 + Bx * x, inf));
    if max([0; -slack]) > feasTol
        error('BMPC:DeltaInfeasible', 'Candidate violates the original full-P2 constraints.');
    end
    % Prepared once by BmpcService_Certificate_Delta for this upper QP.
    % Never factorize the comparison problem again in the evaluation path.
    rowTolerance = 1e-8 * max(1, abs(b0 + Bx * x));
    [delta, I, mu] = bmpc_gap_certificate(prepared, grad, slack, epsilon, rowTolerance);
    details = struct('indices', I(:).', 'slack', -slack(I), 'allSlack', -slack, ...
        'epsilon', epsilon, 'multipliers', mu, 'physicalGradient', grad, ...
        'fullInputDimension', d.nU);
end
