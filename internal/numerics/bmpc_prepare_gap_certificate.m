function prepared = bmpc_prepare_gap_certificate(H, A)
    %BMPC_PREPARE_GAP_CERTIFICATE Constant full-P2 Hessian/inequality whitening.
    % Physical equalities are outside the public problem class.
    R = chol(.5 * (H + H.'));
    W = R' \ A.';
    prepared = struct('R', R, 'W', W, ...
        'nnlsOptions', optimset('Display', 'off', 'TolX', 1e-12, 'MaxIter', 10000));
end
