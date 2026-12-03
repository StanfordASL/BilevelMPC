function [delta, I, mu] = bmpc_gap_certificate(prepared, gradient, slack, epsilon, rowTolerance)
    %BMPC_GAP_CERTIFICATE One shared active/near-active Proposition 3 bound.
    % slack=b-A*U >=0. At epsilon=0, active rows use rowTolerance; otherwise
    % nearly-active rows satisfy slack<=epsilon. Prepared factors are reusable.
    if epsilon == 0
        I = find(slack <= rowTolerance);
    else
        I = find(slack <= epsilon);
    end
    wg = prepared.R' \ gradient(:);
    W = prepared.W(:, I);
    if isempty(I)
        mu = zeros(0, 1);
    else
        % The epsilon=0 NNLS picks multipliers without the small slack cost;
        % the reported bound still adds the true slack*mu term below.
        % The Gram Hessian is often rank-deficient (many active Quadrotor rows),
        % so solve that exact least-squares structure without forming the Gram QP.
        if epsilon == 0
            [mu, ~, ~, flag] = lsqnonneg(W, -wg, prepared.nnlsOptions);
            if flag <= 0 || any(~isfinite(mu))
                error('BMPC:DeltaNNLS', 'Active-set dual NNLS did not converge.');
            end
        else
            K = W.' * W;
            K = .5 * (K + K.');
            q = numel(I);
            dualQP = bmpc_prepare_dense_qp(K, -eye(q), eye(q), 'interior-point-convex');
            solution = bmpc_dense_qp(dualQP, W.' * wg + slack(I), zeros(q, 1));
            if ~solution.accepted
                error('BMPC:DeltaDualQP', 'Near-active dual QP failed original KKT verification.');
            end
            mu = solution.z;
        end
    end
    mu = max(mu, 0);
    % The active-set tolerance may include rows with strictly positive slack.
    % Their dual contribution must NOT be dropped: otherwise this value can
    % undershoot the true optimal-value gap even for a feasible convex QP.
    % For truly active rows slack=0, recovering the paper's Delta exactly.
    % Clipping negative O(tolerance) slack makes the numerical bound conservative.
    delta = .5 * norm(wg + W * mu) ^ 2 + max(slack(I), 0).' * mu;
    if ~isfinite(delta) || delta < -1e-8 * max(1, norm(wg) ^ 2)
        error('BMPC:DeltaFinite', 'Invalid gap bound.');
    end
    delta = max(0, delta);
end
