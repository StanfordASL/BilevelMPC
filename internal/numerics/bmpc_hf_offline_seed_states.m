function seeds = bmpc_hf_offline_seed_states(model, count)
    %BMPC_HF_OFFLINE_SEED_STATES Deterministic QP-only HF construction samples.
    % State trajectory columns precede accepted nominal successor-QP endpoints.
    % This is a preparation algorithm: lower values are evaluated by the
    % canonical original QP while the Explicit map is still unavailable.
    validateattributes(count, {'numeric'}, {'scalar', 'integer', 'nonnegative', 'finite'});
    d = model;
    d.options.AnchorMethod = 'analytic';
    d.options.AnalyticAnchor = true;
    d.options.AnalyticAnchorMaxNorm = 1;
    solver = BmpcService_HF_OfflineSeedSolver(d);
    cleanup = onCleanup(@()delete(solver)); %#ok<NASGU>
    X = zeros(d.core.dimensions.n, count + 1);
    X(:, 1) = d.x0;
    endpoint = zeros(d.core.dimensions.n, count);
    numEndpoint = 0;
    for k = 1:count
        x = X(:, k);
        % Reuse one certified HF numerical coordinator, but the offline solver
        % owns QP-based value evaluation and cannot select any Explicit route.
        r = bmpc_hf_step(d, solver, x);
        if ~r.accepted
            error('BMPC:ValueMapSeeds', ...
                'Offline seed rollout rejected step %d/%d: %s.', ...
                k, count, char(r.status));
        end
        X(:, k + 1) = r.xnext;
        if isstruct(r.endpointValue) && ...
                isfield(r.endpointValue, 'y') && ...
                ~isempty(r.endpointValue.y) && ...
                all(isfinite(r.endpointValue.y))
            numEndpoint = numEndpoint + 1;
            endpoint(:, numEndpoint) = r.endpointValue.y(:);
        end
    end
    seeds = [X, endpoint(:, 1:numEndpoint)];
end
