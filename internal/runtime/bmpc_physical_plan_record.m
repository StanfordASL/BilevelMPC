function rec = bmpc_physical_plan_record(core, x, U, Theta, value, info, recoverTheta)
    % One physical plan layout for PH/P1/P2/P2M/PC. A canonical inverse
    % reference exists only when C_Theta is nonsingular; it is not required
    % to execute PH/P1 or the direct-input PC comparator.
    dimensions = core.dimensions;
    prediction = core.prediction;
    lowerQP = core.lower;
    upperQP = core.upper;
    x = x(:);
    U = U(:);
    Theta = Theta(:);
    % Canonical public stacked physical trajectories; simulator histories
    % remain MATLAB time-by-column arrays and are a different contract.
    rec = struct('U', U, 'X', prediction.Abar * x + prediction.Bbar * U, ...
        'Theta', Theta, 'f', value, 'info', info, 'accepted', logical(info.accepted));
    % ThetaSt(U;x) is the paper's inverse stationarity map, not a second
    % name for the user-selected Theta. It is unavailable if Ctheta is singular.
    rec.ThetaSt = [];
    if ~isempty(recoverTheta)
        rec.ThetaSt = recoverTheta(U, x);
    end
    rec.maxLowerViolation = max([0; lowerQP.A * U - lowerQP.b0 - lowerQP.Bx * x]);
    rec.maxUpperViolation = max([0; upperQP.A * U - upperQP.b0 - upperQP.Bx * x]);
end
