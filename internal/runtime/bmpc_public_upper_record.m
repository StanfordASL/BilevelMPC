function record = bmpc_public_upper_record(core, method, x, raw)
    %BMPC_PUBLIC_UPPER_RECORD Return the upper planned input and its cost F_U.
    % .f is the independently evaluated upper cost; nominal lowerValue is unavailable.
    % Feasible nominal plans do not by themselves certify Lyapunov decrease.
    % All upper results publish U, X, Theta as stacked column vectors.
    % The h/hf Method StepResult is an internal physical solver record:
    % U is planned, Uactual is the lower-realized candidate, TH is the
    % reference, and u is the applied first input. Convert these internal
    % names to the physical upper-result schema before publication.
    method = char(method);
    if any(strcmp(method, {'P2h', 'P2hM', 'P2hf', 'P2hfM'}))
        record = raw;
        record.Theta = raw.TH;
        record.Uact = raw.Uactual; % Explicitly distinguish plan vs lower response.
        record = rmfield(record, {'TH', 'Uactual', 'u'});
        if logical(raw.accepted) && ~isempty(raw.U)
            record.U = raw.U(:);
            record.X = core.prediction.Abar * x(:) + core.prediction.Bbar * record.U;
            record.Theta = record.Theta(:);
            record.Uact = record.Uact(:);
        else
            record.U = [];
            record.X = [];
            record.Theta = [];
            record.Uact = [];
        end
        record.method = method;
        return;
    end
    record = raw;
    if ~any(strcmp(method, {'PH', 'P1', 'P2', 'P2M', 'PC'}))
        return;
    end
    % Numerical acceptance is determined by accepted and info.accepted.
    if ~isstruct(raw) || ~isscalar(raw) || ~isfield(raw, 'accepted') || ~isscalar(raw.accepted) || ...
            ~isfield(raw, 'info') || ~isstruct(raw.info) || ~isscalar(raw.info) || ...
            ~isfield(raw.info, 'accepted') || ~isscalar(raw.info.accepted)
        error('BMPC:UpperRecord', 'Expected a scalar numerical result with accepted and info.accepted.');
    end
    accepted = logical(raw.accepted);
    if logical(raw.info.accepted) ~= accepted
        error('BMPC:UpperRecord', 'Conflicting numerical upper acceptance evidence.');
    end
    record.accepted = accepted;
    record.costMeaning = 'configured-upper-objective';
    record.objectiveSource = 'canonical-physical-QP';
    record.lowerValue = NaN;
    % Require the physical input and reference associated with the accepted plan.
    assert(isfield(raw, 'U') && isfield(raw, 'Theta') && ...
        isfield(raw, 'ThetaSt'), ...
        'BMPC:UpperRecord', 'Missing a required physical plan field.');
    % Public Upper, Lower and Cascade all expose .Theta as the
    % physical stacked Theta, without a duplicate alias.
    % Do not substitute ThetaSt: PH's inverse diagnostic can differ
    % from the actual fixed tracking reference, and PC may not have one.
    record.Theta = raw.Theta;
    record.trackingReferenceCertified = false;
    record.referenceStationarityVerified = false;
    record.f = NaN;
    if ~accepted
        record.U = [];
        record.X = [];
        record.Theta = [];
        record.ThetaSt = [];
        return;
    end
    x = x(:);
    U = raw.U(:);
    d = core.dimensions;
    assert(numel(x) == d.n && numel(U) == d.nU && all(isfinite([x; U])), ...
        'BMPC:UpperRecord', 'Accepted upper input has incorrect physical dimensions.');
    record.X = core.prediction.Abar * x + core.prediction.Bbar * U;
    c = core.upper;
    record.f = bmpc_upper_objective(c, x, U);
    if strcmp(method, 'PH')
        assert(numel(record.Theta) == d.nU, 'BMPC:UpperRecord', ...
            'Accepted PH plan must carry its original fixed reference.');
        record.trackingReferenceCertified = true; % actual accepted lower solve
    elseif any(strcmp(method, {'P2', 'P2M'}))
        l = core.lower;
        % A stationary reference is a planned input, not evidence of lower execution.
        theta = raw.Theta; % Direct optimized Theta=M*Xi; never replace it with PC-style inversion.
        % Compute the original lower-QP gradient once for stationarity and
        % relative residual scaling. Keep independent physical inequality and
        % upper-objective re-evaluation in this public plan verification.
        lowerGradient = l.H * U + l.Cx * x + l.f0;
        grad = lowerGradient - l.Ctheta * theta;
        rowResidual = max([0; l.A * U-l.b0-l.Bx * x]);
        scale = max(1, norm(lowerGradient, inf));
        good = numel(theta) == d.nU && all(isfinite(theta)) && norm(grad, inf) <= 1e-8 * scale && ...
            rowResidual <= 1e-8 * max(1, norm(l.b0 + l.Bx * x, inf));
        record.referenceStationarityVerified = good;
        % The lower tracking solve is certified separately by law.cascade.
        record.trackingReferenceCertified = false;
    end
end
