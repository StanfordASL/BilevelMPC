% Shared PH/public-lower diagnostics on the original constrained lower QP.
% Physical lower solve, active multipliers and upper objective are prepared
% in one place; Method classes never duplicate this calculation.
function [u, U, value, info] = bmpc_original_lower_diagnostic(compiledCore, lowerQPService, x, Theta, constraintTolerance)
    E0 = compiledCore.plant.E0;
    upperQP = compiledCore.upper;
    % PH, P1 and public lower() all use the canonical lower QP
    % service; active-set diagnostics below are derived afterward.
    result = lowerQPService.solve(x, Theta);
    U = result.z;
    infoQP = struct('accepted', result.accepted, ...
        'exitflag', result.exitflag, 'output', result.output, ...
        'lambda', struct('ineqlin', result.mu), ...
        'solver', ['canonical-', result.source], ...
        'maxViolation', result.primal);
    if ~infoQP.accepted
        error('BilevelMPC:LowerQPSolveFailed', 'Lower QP failed at x=[%s].', num2str(x.'));
    end
    info = bmpc_lower_active_diagnostic(compiledCore, U, Theta, x, infoQP, ...
        constraintTolerance);
    u = E0 * U;
    value = bmpc_upper_objective(upperQP, x, U);
end

function info = bmpc_lower_active_diagnostic(core, U, Theta, x, infoQP, ctol)
    %BMPC_LOWER_ACTIVE_DIAGNOSTIC Return lower-QP active constraints and multipliers.
    lowerQP = core.lower;
    G_L = lowerQP.A;
    b_L = lowerQP.b0 + lowerQP.Bx * x(:);
    H_L = lowerQP.H;
    C_x = lowerQP.Cx;
    C_Theta = lowerQP.Ctheta;
    g = G_L * U - b_L;
    rowScale = max(1, sqrt(sum(G_L .^ 2, 2)));
    gn = g ./ rowScale;
    activeTol = 1e-7;
    activeTol = max(activeTol, 10 * ctol);
    multiplierTol = 1e-8;
    multiplierSlackTol = 100 * ctol;

    % solve_lower constructs this fixed numerical record before the
    % active-set diagnostic; missing multipliers indicate a broken internal contract.
    muRaw = infoQP.lambda.ineqlin;
    bySlack = gn >= -activeTol;
    byMultiplierRaw = muRaw > multiplierTol;
    byMultiplier = byMultiplierRaw & gn >= -multiplierSlackTol;
    I = find(bySlack | byMultiplier);

    grad = H_L * U + (C_x * x + lowerQP.f0 - C_Theta * Theta);
    muUsed = zeros(size(G_L, 1), 1);
    if ~isempty(I)
        muUsed(I) = lsqnonneg(G_L(I, :)', -grad);
    end

    info = infoQP;
    info.activeSet = I(:).';
    info.activeBySlack = find(bySlack).';
    info.activeByMultiplierRaw = find(byMultiplierRaw).';
    info.activeByMultiplier = find(byMultiplier).';
    info.rejectedMultiplierRows = find(byMultiplierRaw & ~byMultiplier).';
    info.activeNormalizedResidual = gn;
    info.activeMultipliers = muRaw;
    info.activeMultipliersUsed = muUsed;
    info.stationarityResidual = norm(grad + G_L' * muRaw, inf);
    info.thresholdedStationarityResidual = norm(grad + G_L' * muUsed, inf);
    info.complementarityResidual = norm(muUsed .* g, inf);
    % Report the backend that actually solved (or analytically certified) the QP.
    info.solver = infoQP.solver;
end
