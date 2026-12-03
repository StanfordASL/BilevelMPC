function a = bmpc_value_lower_solve(d, y)
    %LOWER_SOLVE Original modified lower value through ONE canonical QP service.
    % Witness-specific physical rollout, primal value and dual evidence remain
    % independent postprocessing, not an alternate QP coefficient source.
    core = d.core;
    o = d.options;
    y = y(:);
    assert(numel(y) == core.dimensions.n && all(isfinite(y)), 'BMPC:WitnessState', 'Invalid next state.');
    qp = d.lowerService.solve(y, [], o);
    W = qp.z;
    mu = qp.mu;
    if all(isfinite(W))
        [J, Y] = bmpc_hf_witness_cost(d, W, y);
    else
        J = NaN;
        Y = nan(core.dimensions.n, core.dimensions.N + 1);
    end
    kkt = struct('primal', qp.primal, 'dual', max([0; -mu]), ...
        'stationarity', qp.stationarity, 'complementarity', qp.complementarity);
    iterations = 0;
    if isstruct(qp.output) && isfield(qp.output, 'iterations')
        iterations = qp.output.iterations;
    end
    numeric = qp.numericCall;
    quadOK = numeric && qp.accepted;
    failure = '';
    if ~qp.accepted
        failure = 'canonical_lower_qp_rejected';
    end
    valid = qp.accepted && all(isfinite([W; mu; J; Y(:)])) && ...
        kkt.primal <= o.LinearTolerance && kkt.dual <= o.KKTTolerance && ...
        kkt.stationarity <= o.KKTTolerance && ...
        kkt.complementarity <= o.KKTTolerance;
    a = struct('W', W, 'y', y, 'Y', Y, 'mu', mu, 'value', J, ...
        'source', qp.source, 'quadprogCalled', numeric, ...
        'quadprogAccepted', quadOK, ...
        'quadprogExitflag', qp.exitflag, ...
        'quadprogIterations', iterations, 'quadprogFailure', failure, ...
        'accepted', valid, 'optimal', valid, 'status', qp.exitflag, ...
        'iterations', iterations, ...
        'kkt', kkt, 'dynamicsResidual', 0);
end
