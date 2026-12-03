% MIMO SHIFTED EQUILIBRIUM  Public-API example with coupled dynamics.
% Two states, two inputs and both equilibrium components nonzero. Unlike
% the scalar example, the reference equilibrium requires a full-rank MIMO
% steady-state map. All checks use original physical coordinates.
setup_BilevelMPC();
mimoModel = struct('A', [.70, .08; -.04, .78], 'B', [.24, .04; .03, .17]);
mimoInputEq = [.30; -.23];
mimoStateEq = (eye(2) - mimoModel.A) \ (mimoModel.B * mimoInputEq);
mimo = struct('N', 3, 'SampleTime', .2, 'model', mimoModel);
mimo.lower.cost = struct('Q', diag([1, 1.2]), 'R', diag([1, 1.3]), 'Q0', diag([1, 1.2]));
mimo.lower.terminalDesign = struct('method', 'dare-invariant-polytope');
mimoStateRows = [eye(2); -eye(2)];
mimo.lower.constraints = struct('bounds', struct('uMin', -ones(2, 1), 'uMax', ones(2, 1)), ...
    'stage', struct('Cx', mimoStateRows, 'c', 2 * ones(4, 1), 'stateTime', 'next'), ...
    'terminalSeed', struct('A', mimoStateRows, 'b', ones(4, 1)));
mimo.upper.cost = struct('Q', eye(2), 'R', .7 * eye(2), 'P', zeros(2), ...
    'referenceState', mimoStateEq, 'referenceInput', mimoInputEq);
mimo.upper.constraints = struct('stage', struct('Cx', mimoStateRows, 'c', 2 * ones(4, 1), 'stateTime', 'next'));
mimo.stabilityTarget = struct('x', mimoStateEq, 'u', mimoInputEq);
mimoRequest = struct('Alpha', .95, 'Gamma', .01, ...
    'preparation', struct('Offline', struct('BuildValueMap', false, 'MaxSeedQPs', 0)));
mimoP2 = BilevelMPC(mimo, 'P2');
mimoPC = BilevelMPC(mimo, 'PC');
mimoH = BilevelMPC(mimo, 'P2h', mimoRequest);
mimoFeasibleRequest = mimoRequest;
mimoFeasibleRequest.M = kron(ones(mimo.N, 1) / sqrt(mimo.N), eye(2));
mimoFeasibleRequest.preparation.Offline = struct('BuildValueMap', true, 'MaxSeedQPs', 24);
mimoFeasibleRequest.preparation.Duration = mimo.N * mimo.SampleTime;
mimoHF = BilevelMPC(mimo, 'P2hfM', mimoFeasibleRequest);
mimoGuard = onCleanup(@()close_mimo_laws(mimoP2, mimoPC, mimoH, mimoHF));
assert(norm(mimoModel.A * mimoStateEq + mimoModel.B * mimoInputEq - mimoStateEq, inf) < 1e-13 && ...
    all(abs(mimoStateEq) > 1e-2) && all(abs(mimoInputEq) > 1e-2), ...
    'Example:MIMOEquilibrium', 'Specified equilibrium does not solve physical MIMO dynamics.');
mimoX = mimoStateEq + [.03; -.025];
mimoNominal = mimoP2.upper(mimoX);
mimoCentral = mimoPC.upper(mimoX);
assert(mimoNominal.accepted && mimoCentral.accepted && ...
    norm(mimoNominal.U - mimoCentral.U, inf) < 3e-5, ...
    'Example:MIMOEquivalence', 'Physical-input P2 and PC differ for the shifted MIMO system.');
mimoMaximumDecrease = 0;
mimoMaximumTracking = 0;
for mimoLaw = {mimoH, mimoHF}
    controller = mimoLaw{1};
    valueNow = controller.lowerValue(mimoX);
    step = controller.cascade(mimoX);
    assert(step.accepted && ~step.referenceBypass && isfinite(valueNow.upper) && valueNow.upper > 0, ...
        'Example:MIMOAcceptance', 'A shifted MIMO successor-value cascade was rejected.');
    nextState = mimoModel.A * mimoX + mimoModel.B * step.u;
    valueNext = controller.lowerValue(nextState);
    violation = valueNext.upper - mimoRequest.Alpha * valueNow.upper;
    assert(valueNext.accepted && isfinite(valueNext.upper) && violation <= 1e-7 && ...
        step.maxLowerViolation <= 1e-7 && step.maxUpperViolation <= 1e-7, ...
        'Example:MIMODecrease', 'Shifted MIMO successor-value decrease/physical constraints failed.');
    mimoMaximumDecrease = max(mimoMaximumDecrease, max(0, violation));
    mimoMaximumTracking = max(mimoMaximumTracking, step.cascadeError);
    equilibriumStep = controller.cascade(mimoStateEq);
    assert(equilibriumStep.accepted && norm(equilibriumStep.u - mimoInputEq, inf) < 1e-7 && ...
        equilibriumStep.currentLowerValue < 1e-8, ...
        'Example:MIMOStationarity', 'The shifted MIMO equilibrium was not preserved.');
end
fprintf('[Shifted MIMO] PASS: 2 states/2 inputs; P2-PC error %.3g, max decrease residual %.3g, cascade error %.3g.\n', ...
    norm(mimoNominal.U - mimoCentral.U, inf), mimoMaximumDecrease, mimoMaximumTracking);
clear mimoGuard mimoP2 mimoPC mimoH mimoHF;

function close_mimo_laws(varargin)
    for i = 1:numel(varargin)
        varargin{i}.close();
    end
end
