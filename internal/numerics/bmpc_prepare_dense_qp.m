function c = bmpc_prepare_dense_qp(H, A, metric, algorithm)
    % Fixed whitening and option preparation, outside online timing.

    %% A. Symmetric Hessian and positive-definite whitening metric.
    H = (H + H') / 2;
    [L, p] = chol((metric + metric') / 2);
    assert(p == 0, 'BMPC:Metric', 'Whitening metric must be positive definite.');
    V = L \ eye(size(H));
    Ht = V' * H * V;
    Ht = (Ht + Ht') / 2;

    %% B. Prepared inequality rows and reusable quadprog data.
    At = A * V;
    sc = max(1, sqrt(sum(At .^ 2, 2)));
    At = bsxfun(@rdivide, At, sc);
    [R, pd] = chol(H);
    c = struct('H', H, 'A', A, 'V', V, 'Ht', Ht, 'At', At, 'scale', sc, 'cholH', R, 'isPD', pd == 0);
    c.options = bmpc_qp_options(algorithm);
end
