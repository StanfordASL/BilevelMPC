function a = bmpc_exact_assets(d)
    % Orthogonal completion of the physical witness cost. In particular, do not
    % replace the constrained witness by an unconstrained lower-value formula.
    core = d.core;
    r = d.r;
    q = d.q;
    n = core.dimensions.n;
    SQ = exact_psd_factor(core.lower.Q);
    SP = exact_psd_factor(core.terminal.P);
    SR = chol(core.lower.R);
    Sbar = blkdiag(kron(eye(core.dimensions.N - 1), SQ), SP);
    Rbar = kron(eye(core.dimensions.N), SR);
    Lw = [zeros(size(SQ, 1), q); Sbar * core.prediction.Bbar; Rbar];
    Ly = [SQ; Sbar * core.prediction.Abar; zeros(q, n)];
    [~, Rjoint] = qr([Lw, Ly], 0);
    Rw = Rjoint(1:q, 1:q);
    Ry = Rjoint(1:q, q + 1:end);
    Sy = Rjoint(q + 1:end, q + 1:end);
    % 2*J_L(W;y)=||Rw*W+Ry*y||^2+||Sy*y||^2. R>0 makes Rw invertible.
    Kw = Rw \ eye(q);
    Dw = -(Rw \ Ry);
    Rr = chol(0.5 * (d.Hred + d.Hred'));
    Jr = Rr \ eye(r);
    % G_L*W <= b_L0 + B_Lx*y and W = D_w*y + K_w*v.
    % Therefore G_L*K_w*v + (G_L*D_w - B_Lx)*y <= b_L0.
    G_L = core.lower.A;
    B_Lx = core.lower.Bx;
    Ew = G_L * Dw - B_Lx;
    a = struct('Rr', Rr, 'Jr', Jr, 'Kw', Kw, 'Dw', Dw, ...
        'LzC', [Sy * d.F * Jr, zeros(size(Sy, 1), q); zeros(q, r), eye(q)], ...
        'Lx', [Sy * d.Ax; zeros(q, n)], ...
        'A', [d.Ar * Jr, zeros(size(d.Ar, 1), q); Ew * d.F * Jr, G_L * Kw], ...
        'b', [[core.lower.b0; core.upper.b0]; core.lower.b0], 'E', [d.Exr; Ew * d.Ax]);
    a.options = d.qcqpOptions;
end

function S = exact_psd_factor(Q)
    Q = 0.5 * (Q + Q');
    [V, D] = eig(Q);
    e = real(diag(D));
    assert(min(e) >= -1e-12 * max(1, norm(Q, 2)), 'BMPC:ConeCost', 'Cone cost must be positive semidefinite.');
    S = diag(sqrt(max(0, e))) * V';
end
