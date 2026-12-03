function report = bmpc_theory_diagnostics(prepared)
    %BMPC_THEORY_DIAGNOSTICS Evaluate mathematical assumptions and conditioning.
    % A verified numerical condition applies to the prepared model and tolerance;
    % finite-horizon trials do not prove global stability or robustness.

    %% A. Prepared physical model, equilibrium and numerical provenance.
    % Read the validated model and certificates; do not resolve an MPC again.
    policy = char(prepared.publicMetadata.terminalPolicy);
    method = prepared.methodSpec;
    name = method.name;
    % The selected formulation and terminal policy determine applicable conditions.
    hasDecrease = method.stabilizing;
    % Report the condensed physical QP and the available Lyapunov certificate.
    core = prepared.core;
    theory = prepared.publicMetadata.theorySource; % Guaranteed by the prepared Method Executor contract.
    HL = core.lower.H;
    HU = core.upper.H;
    CTheta = core.lower.Ctheta;
    A = core.plant.A;
    B = core.plant.B;
    n = size(A, 1);
    m = size(B, 2);
    relTol = 1e-10;
    report = struct('Schema', 'BMPC-TheoryDiagnostics-v3', ...
        'Method', name, 'Formulation', method_optimization_name(method.family), ...
        'TerminalPolicy', policy);
    report.ValueFunction = 'none';
    if method.stabilizing
        report.ValueFunction = 'modified-constrained-lower-value';
    end
    report.Core = core; % same immutable-by-value public canonical schema
    % diagnostics('core') reports the prepared physical prediction and QP.
    report.Stability = theory.stability;
    report.SolverSettings = theory.solverSettings;
    report.Provenance = struct('Source', 'canonical-physical-core-and-prepared-certificates', ...
        'RecomputedOptimization', false, 'RecomputedCertificate', false, ...
        'RelativeTolerance', relTol);
    report.Model = struct('StateDimension', n, 'InputDimension', m, ...
        'RankIminusA', NaN, 'RankS', NaN, ...
        'SingularValuesIminusA', [], 'SingularValuesS', [], ...
        'SteadySubspaceResidual', NaN, 'RankZ', NaN);
    report.StabilityTarget = core.target;
    % Report the steady-state solution and its optimality conditions.
    st = theory.steady;
    report.Steady = struct('BasisSource', char(st.basisSource), ...
        'Zx', st.Zx, 'Zu', st.Zu, 'Theta', st.theta, ...
        'EquilibriumState', st.x(:), 'EquilibriumInput', st.u(:), ...
        'DynamicResidual', NaN, 'ReferenceResidual', NaN, ...
        'StageValue', st.stageValue, 'KKTStatus', st.kkt.Status, 'KKT', st.kkt);
    Zx = report.Steady.Zx;
    Zu = report.Steady.Zu;
    if n > 0 && m > 0 && isequal(size(A), [n, n]) && ...
            isequal(size(B), [n, m]) && all(isfinite([A(:); B(:)]))
        SI = eye(n) - A;
        S = [SI, -B];
        report.Model.RankIminusA = rank(SI);
        report.Model.RankS = rank(S);
        report.Model.SingularValuesIminusA = svd(SI);
        report.Model.SingularValuesS = svd(S);
        if isequal(size(Zx), [n, m]) && isequal(size(Zu), [m, m])
            Z = [Zx; Zu];
            report.Model.RankZ = rank(Z);
            report.Model.SteadySubspaceResidual = norm(S * Z, 'fro');
        end
        xs = report.Steady.EquilibriumState;
        us = report.Steady.EquilibriumInput;
        if numel(xs) == n && numel(us) == m
            report.Steady.DynamicResidual = norm(S * [xs; us]);
            if isequal(size(Zx), [n, m]) && isequal(size(Zu), [m, m])
                th = report.Steady.Theta;
                if numel(th) == m
                    report.Steady.ReferenceResidual = norm([xs; us] - [Zx; Zu] * th);
                end
            end
        end
    end

    %% B. Stationarity coupling, reduced Hessian and conditioning.
    % Reference-to-stationarity coupling: GMbar=-CTheta.
    % Its condition number depends on the chosen steady-state basis.
    Q = core.lower.Q;
    R = core.lower.R;
    P = core.terminal.P;
    GMQ = [];
    GMP = [];
    if n > 0 && m > 0 && isequal(size(Q), [n, n]) && ...
            isequal(size(P), [n, n]) && isequal(size(R), [m, m]) && ...
            isequal(size(Zx), [n, m]) && isequal(size(Zu), [m, m])
        GMQ = B' * Q * Zx + R * Zu;
        GMP = B' * P * Zx + R * Zu;
    end
    report.Conditioning = struct('CTheta', matrix_metrics(CTheta), ...
        'HL', matrix_metrics(HL), 'HU', matrix_metrics(HU), ...
        'GMQ', matrix_metrics(GMQ), 'GMP', matrix_metrics(GMP), ...
        'GMbar', matrix_metrics(-CTheta), ...
        'HReduced', matrix_metrics([]), 'BlockingRank', NaN, ...
        'ReducedCoordinates', 'reference-analysis Hessian; NOT the numerical solver condition number');
    report.Conditioning.PhysicalInputCoordinates = 'U is the plant-input sequence; no prestabilization';
    report.Conditioning.ReferenceFull = matrix_metrics([]);
    report.Conditioning.ReferenceBlocked = matrix_metrics([]);
    report.Conditioning.RequestedBlockingRank = NaN;
    if ~isempty(HL) && ~isempty(CTheta) && ~isempty(HU)
        inputMap = HL \ CTheta;
        report.Conditioning.ReferenceFull = matrix_metrics(inputMap' * HU * inputMap);
    end
    report.Conditioning.FullReferenceDimension = size(CTheta, 2);
    if ~isempty(prepared.publicMetadata.blockingMatrix) && ~isempty(HL) && ~isempty(HU) && ~isempty(CTheta)
        M = prepared.publicMetadata.blockingMatrix;
        if size(CTheta, 2) == size(M, 1) && ...
                size(HL, 1) == size(CTheta, 1) && ...
                size(HL, 1) == size(HL, 2) && size(HU, 1) == size(HU, 2) && ...
                size(HU, 1) == size(HL, 1)
            map = HL \ (CTheta * M);
            Hred = map' * HU * map;
            report.Conditioning.ReferenceBlocked = matrix_metrics((Hred + Hred') / 2);
            report.Conditioning.RequestedBlockingRank = rank(M);
        end
    end
    % SolverHessian describes the numerical decision coordinates of the method.
    solver = theory.solverHessian;
    report.Conditioning.SolverHessian = matrix_metrics(solver.H);
    report.Conditioning.SolverCoordinates = solver.Coordinates;
    report.Conditioning.SolverHessianRole = solver.Role;

    %% C. Paper assumptions H1-H3 and reference nonsingularity.
    % Verified finite-dimensional ranks are not a global stability proof.
    statusH1 = 'not-checked';
    reasonH1 = 'Physical steady subspace data unavailable.';
    if n > 0 && m > 0 && isfinite(report.Model.RankS)
        statusH1 = 'conditional';
        reasonH1 = 'Full-row-rank S checked; basis not available.';
        if report.Model.RankS < n
            statusH1 = 'violated';
            reasonH1 = 'Rank deficient steady-state equation.';
        elseif isfinite(report.Model.RankZ)
            residual = report.Model.SteadySubspaceResidual;
            scale = max(1, norm([eye(n)-A, -B], 'fro') * norm([Zx; Zu], 'fro'));
            if report.Model.RankZ == m && residual <= relTol * scale
                statusH1 = 'verified';
                reasonH1 = 'Finite-precision rank and nullspace-residual checks pass.';
            else
                statusH1 = 'violated';
                reasonH1 = 'Prepared steady basis is not a full nullspace basis.';
            end
        end
    end
    lower = report.Conditioning.HL;
    upper = report.Conditioning.HU;
    coupling = report.Conditioning.CTheta;
    % H2 requires Qbar>=0 and Rbar>0, in addition to H_L>0.
    weightStatus = lower_weight_status(core, n, m, relTol);
    if ~lower.PositiveDefinite && ~isempty(HL)
        h2 = assessment('violated', 'Prepared lower Hessian failed SPD check.', ...
            'compiled-lower-QP', 'finite-dimensional quadratic/affine', relTol);
    elseif strcmp(weightStatus, 'violated')
        h2 = assessment('violated', 'Lower tracking Q/P/R weight assumptions failed.', ...
            'prepared-lower-weights', 'tracking-QP H2', relTol);
    elseif lower.PositiveDefinite && strcmp(weightStatus, 'verified')
        h2 = assessment('verified', 'Qbar PSD, Rbar PD, H_L SPD, and affine constraints checked.', ...
            'prepared-lower-weights-and-QP', 'finite-dimensional quadratic/affine', relTol);
    else
        h2 = assessment('not-checked', ...
            'Lower Q/P/R matrices are incomplete; H_L alone cannot verify H2.', ...
            'prepared-QP', 'tracking-QP H2', relTol);
    end
    if upper.PositiveDefinite
        h3 = assessment('verified', 'Prepared quadratic upper objective is strongly convex and coercive.', ...
            'compiled-upper-QP', 'quadratic and affine compiled model', relTol);
        a2 = assessment('verified', 'Upper Hessian SPD and compiled inequalities affine.', ...
            'compiled-upper-QP', 'quadratic/affine model', relTol);
    elseif isempty(HU)
        h3 = assessment('not-checked', 'Upper objective data unavailable.', ...
            'prepared-QP', 'unknown', relTol);
        a2 = h3;
    else
        h3 = assessment('conditional', ...
            'Upper Hessian is not SPD; coercivity requires a separate argument.', ...
            'compiled-upper-QP', 'quadratic/affine model', relTol);
        a2 = assessment('violated', 'Upper strong convexity is not established.', ...
            'compiled-upper-QP', 'quadratic/affine model', relTol);
    end
    if isempty(CTheta)
        a1 = assessment('not-checked', 'CTheta was not supplied.', ...
            'compiled-QP', 'unknown', relTol);
    elseif coupling.Size(1) ~= coupling.Size(2) || coupling.Rank < coupling.Size(1)
        a1 = assessment('violated', 'CTheta is not numerically nonsingular.', ...
            'compiled-QP', 'reference-to-input map', relTol);
    elseif coupling.SigmaMin <= relTol * max(1, coupling.SigmaMax)
        a1 = assessment('conditional', ...
            'Near-singular CTheta: exact rank does not imply reliable numerical inversion.', ...
            'compiled-QP', 'reference-to-input map', relTol);
    else
        a1 = assessment('verified', 'CTheta is numerically nonsingular.', ...
            'compiled-QP', 'reference-to-input map', relTol);
    end
    report.Assumptions = struct( ...
        'H1', assessment(statusH1, reasonH1, 'physical-model', 'linear LTI steady subspace', relTol), ...
        'H2', h2, 'H3', h3, 'Assumption1', a1, 'Assumption2', a2);

    %% D. Local Lyapunov, terminal invariance and decrease evidence.
    local = struct('Status', 'not-checked', 'Scope', 'no local certificate attached', ...
        'ValueMatrix', [], 'ValueNormalization', 'not-checked', ...
        'Gain', [], 'ClosedLoopEigenvalues', [], 'AlphaL', NaN, 'GammaL', NaN, ...
        'BetaLower', NaN, 'BetaUpper', NaN, ...
        'GammaInput', NaN, 'GammaLowerTerminal', NaN, ...
        'GammaLowerPhysical', NaN, 'GammaUpperStage', NaN, 'GammaReusable', NaN, ...
        'PhysicalEnvelopeExcess', NaN, 'LowerEquilibriumMargin', NaN, ...
        'UpperEquilibriumMargin', NaN, 'IndependentValueResidual', NaN, ...
        'LimitingStage', NaN, 'LimitingInput', NaN, ...
        'LimitingTerminalRow', NaN, ...
        'DAREresidual', NaN, 'TerminalFacets', NaN);
    if isfield(core, 'local')
        c = core.local.certificate;
        local.Status = 'conditional';
        local.Scope = 'local LQR ellipsoid; terminal policy may need separate invariance check';
        local.ValueMatrix = field_or(c, 'valueMatrix', []);
        local.ValueNormalization = 'V_L(e)=e''*ValueMatrix*e (ValueMatrix=P_L/2)';
        local.Gain = field_or(c, 'K', []);
        local.AlphaL = field_or(c, 'alphaL', NaN);
        local.GammaL = field_or(c, 'gammaL', NaN);
        local.BetaLower = field_or(c, 'betaLower', NaN);
        local.BetaUpper = field_or(c, 'betaUpper', NaN);
        local.GammaInput = field_or(c, 'gammaInput', NaN);
        local.GammaLowerTerminal = field_or(c, 'gammaLowerTerminal', NaN);
        local.GammaLowerPhysical = field_or(c, 'gammaLowerPhysical', NaN);
        local.GammaUpperStage = field_or(c, 'gammaUpperStage', NaN);
        local.GammaReusable = field_or(c, 'gammaReusable', NaN);
        local.LimitingStage = field_or(c, 'limitingStage', NaN);
        local.LimitingInput = field_or(c, 'limitingInput', NaN);
        local.LimitingTerminalRow = field_or(c, 'limitingTerminalRow', NaN);
        local.DAREresidual = field_or(c, 'dareResidualNorm', NaN);
        % Independently check the local *modified lower value* and physical
        % constraints using the compiled original QP, not the F1 row builder.
        [local.Status, physicalEvidence] = verify_local_assumptions(core, c, relTol);
        local.PhysicalEnvelopeExcess = physicalEvidence.MaxExcess;
        local.LowerEquilibriumMargin = physicalEvidence.MinLowerMargin;
        local.UpperEquilibriumMargin = physicalEvidence.MinUpperMargin;
        local.IndependentValueResidual = physicalEvidence.ValueResidual;
    elseif hasDecrease
        c = theory.certificate;
        local.Status = 'conditional';
        local.Scope = 'equilibrium-centered successor-value ellipsoid and terminal DARE checks';
        local.ValueMatrix = field_or(c, 'P', []);
        local.ValueNormalization = 'V_L(e)=0.5*e''*ValueMatrix*e, e=x-x_inf';
        local.GammaReusable = field_or(c, 'rho', NaN) / 2;
        local.Gain = core.terminal.K;
        local.TerminalFacets = size(core.terminal.Hf, 1);
    end
    if n > 0 && m > 0 && isequal(size(local.Gain), [m, n])
        local.ClosedLoopEigenvalues = eig(A - B * local.Gain);
    end
    terminalEvidence = struct('Status', 'not-checked', 'Method', 'not-recorded', 'DAREresidual', NaN, 'DARERelativeResidual', NaN, ...
        'Facets', NaN, 'PreimageHistory', [], 'ConstructionMaxExcess', NaN, 'IndependentVerificationMaxExcess', NaN, 'Provenance', 'not-recorded');
    t = theory.terminal;
    if ~isempty(t)
        terminalEvidence.Method = t.method;
        terminalEvidence.Provenance = t.TerminalProvenance;
        terminalEvidence.DAREresidual = t.DAREResidual;
        terminalEvidence.DARERelativeResidual = t.DARERelativeResidual;
        terminalEvidence.Facets = size(t.Hf, 1);
        terminalEvidence.PreimageHistory = t.TerminalPreimageHistory;
        terminalEvidence.ConstructionMaxExcess = t.TerminalMaxExcess;
        terminalEvidence.IndependentVerificationMaxExcess = t.TerminalVerificationExcess;
        if strcmp(t.method, 'dare-invariant-polytope') && isfinite(t.TerminalMaxExcess) && t.TerminalMaxExcess <= 3e-7
            terminalEvidence.Status = 'verified'; % recorded finite-precision LP evidence, not a global controller proof
        else
            terminalEvidence.Status = 'not-checked'; % supplied terminal rows alone are not an invariance certificate
        end
        local.DAREresidual = t.DAREResidual;
        local.TerminalFacets = size(t.Hf, 1);
    end
    local.LocalFeasibilityRatio = NaN;
    local.TerminalDecreaseMinEigenvalue = NaN;
    if hasDecrease
        local.LocalFeasibilityRatio = theory.localFeasibilityRatio;
        local.TerminalDecreaseMinEigenvalue = theory.localDecreaseMinEigenvalue;
    end
    report.Certificates = struct('Lower', local, 'Terminal', terminalEvidence);
    if ~isempty(theory.decreaseContract)
        report.Certificates.Decrease = theory.decreaseContract;
    end
    if strcmp(local.Status, 'verified')
        a31 = assessment('verified', ...
            'DARE, local modified lower-value identity, contraction and all original physical rows checked.', ...
            'independently-checked-local-LQR-certificate', ...
            'finite-precision local sublevel V_L <= GammaL (not global stability)', relTol);
    elseif strcmp(local.Status, 'violated')
        a31 = assessment('violated', ...
            'The attached LQR certificate failed an independent value, decrease or physical-row check.', ...
            'independently-checked-local-LQR-certificate', 'local physical sublevel', relTol);
    else
        a31 = assessment('not-checked', 'No independently validated local lower stability proof.', ...
            'prepared-model', 'no guaranteed stability region', relTol);
    end
    report.Assumptions.Assumption3Part1 = a31;

    %% E. Method-specific qualification of the diagnostic report.
    report = select_method(report, method, prepared.publicMetadata.blockingMatrix);
end

function report = select_method(report, method, blockingMatrix)
    % Interpret the assumptions applicable to the selected formulation.
    report.Method = method.name;
    c = report.Conditioning;
    report.LyapunovImplementation = 'none';
    if method.exact
        report.LyapunovImplementation = 'exact-qcqp-fmincon-sqp';
    elseif method.feasible
        report.LyapunovImplementation = 'ellipsoid-feasible-construction';
    end
    c.HReduced = matrix_metrics([]);
    c.BlockingRank = NaN;
    if strcmp(method.family, 'reduced') || method.stabilizing
        if method.blocked
            c.HReduced = c.ReferenceBlocked;
            c.BlockingRank = c.RequestedBlockingRank;
        else
            c.HReduced = c.ReferenceFull;
            c.BlockingRank = c.FullReferenceDimension;
        end
    end
    report.Conditioning = c;
    local = report.Certificates.Lower;
    tol = report.Provenance.RelativeTolerance;
    validLqr = strcmp(local.Status, 'verified') && ...
        strcmp(report.Assumptions.Assumption1.Status, 'verified') && ...
        strcmp(report.Assumptions.H2.Status, 'verified') && ...
        strcmp(report.Assumptions.H3.Status, 'verified');
    % Assumption 3-2 is an existential property of the lower value,
    % original physical constraints, and reference subspace im(M). It is
    % independent of the nominal/h/hf execution policy and of the selected
    % numerical solver or its requested Alpha/Gamma settings.
    % Proposition 5 gives a witness: alpha=alphaL and any
    % 0<gamma<=gammaReusable, when im(M) contains im(M1).
    isReducedFormulation = any(strcmp(method.family, {'reduced', 'exact', 'feasible'}));
    reusable = false;
    if isReducedFormulation && validLqr && ...
            isfinite(local.GammaReusable) && local.GammaReusable > 0 && ...
            local.GammaReusable <= local.GammaL * (1 + 1e-8)
        reusable = satisfies_local_reusability(report.Core, method.blocked, blockingMatrix);
    end
    if isReducedFormulation && reusable
        a32 = assessment('verified', ...
            'Proposition 5 witness: alpha=alphaL and 0<gamma<=gammaReusable; lower/upper physical rows, lower stationarity and im(M1) inclusion checked. The nominal law need not impose decrease.', ...
            'independent-local-LQR-and-reference-span', ...
            'existential local reusability for this reference subspace, not solver acceptance', tol);
    else
        a32 = assessment('not-checked', ...
            'No independently verified Assumption 3-2 inclusion for this subspace; a failed sufficient test does not establish violation.', ...
            'prepared-model', 'Assumption 3-2 existential inclusion', tol);
    end
    report.Assumptions.Assumption3Part2 = a32;
    % Unlike Assumption 3-2, this is a selected h/hf IMPLEMENTATION check:
    % whether the particular Alpha/Gamma request lies within the same
    % Proposition 5 witness. Failure only means this witness is insufficient.
    if method.stabilizing
        report.Certificates.Decrease.LocalWitnessCoversSelectedRegion = ...
            reusable && isfinite(report.Stability.alpha) && ...
            report.Stability.alpha >= local.AlphaL - 1e-10 && ...
            report.Stability.alpha < 1 && ...
            isfinite(report.Stability.gamma) && report.Stability.gamma > 0 && ...
            report.Stability.gamma <= local.GammaReusable * (1 + 1e-8);
    end
end

function [status, evidence] = verify_local_assumptions(core, cert, tolerance)
    %VERIFY_LOCAL_ASSUMPTIONS Independent physical check of the F1 result.
    % These checks do NOT run the F1 certificate builder or an online MPC.
    evidence = struct('MaxExcess', NaN, 'MinLowerMargin', NaN, ...
        'MinUpperMargin', NaN, 'ValueResidual', NaN);
    status = 'violated';
    n = core.dimensions.n;
    m = core.dimensions.m;
    N = core.dimensions.N;
    W = cert.valueMatrix;
    P = cert.P;
    K = cert.K;
    if ~isequal(size(W), [n, n]) || ~isequal(size(P), [n, n]) || ...
            ~isequal(size(K), [m, n]) || any(~isfinite([W(:); P(:); K(:)])) || ...
            ~isfinite(cert.alphaL) || cert.alphaL <= 0 || cert.alphaL >= 1 || ...
            ~isfinite(cert.gammaReusable) || cert.gammaReusable <= 0 || ...
            ~isfinite(cert.gammaL) || cert.gammaL <= 0
        return;
    end
    [L, flag] = chol(W, 'lower');
    if flag ~= 0 || norm(2 * W - P, 'fro') > ...
            1e-8 * max(1, norm(P, 'fro'))
        return;
    end
    Acl = core.plant.A - core.plant.B * K;
    contraction = max(real(eig(Acl' * W * Acl, W)));
    dare = P - Acl' * P * Acl - core.lower.Q - K' * core.lower.R * K;
    if ~isfinite(contraction) || abs(contraction - cert.alphaL) > 1e-7 || ...
            norm(dare, 'fro') > 1e-7 * max(1, norm(P, 'fro'))
        return;
    end
    % The paper modifies the lower objective by adding the missing initial
    % Q term: the *actual condensed QP* must yield 2*W=P locally, regardless
    % of whether the physical source Q0 was zero (Toy) or Q (Quadrotor).
    LQ = core.lower;
    V = core.lowerValue.modifiedLowerY - LQ.Cx' * (LQ.H \ LQ.Cx);
    V = .5 * (V + V');
    evidence.ValueResidual = norm(V - 2 * W, 'fro');
    if evidence.ValueResidual > 1e-7 * max(1, norm(2 * W, 'fro'))
        return;
    end
    Ueq = kron(ones(N, 1), core.target.u(:));
    T = zeros(N * m, n);
    Ak = eye(n);
    for k = 0:N - 1
        T(k * m + (1:m), :) = -K * Ak;
        Ak = Acl * Ak;
    end
    % The candidate must be the actual unconstrained original lower-QP
    % optimizer at the fixed equilibrium reference, not merely a feasible
    % stabilizing input. The condensed stationarity Jacobian is independent.
    ThetaEq = kron(ones(N, 1), core.target.theta(:));
    gEq = LQ.H * Ueq + LQ.Cx * core.target.x(:) + LQ.f0 - ...
        LQ.Ctheta * ThetaEq;
    gScale = max(1, norm(LQ.H * Ueq, inf) + norm(LQ.Ctheta * ThetaEq, inf));
    if norm(gEq, inf) > 1e-8 * gScale || ...
            norm(T - core.stationarity.D, 'fro') > 1e-7 * max(1, norm(T, 'fro'))
        return;
    end
    G = [core.lower.A; core.upper.A];
    Bx = [core.lower.Bx; core.upper.Bx];
    b0 = [core.lower.b0; core.upper.b0];
    margins = b0 + Bx * core.target.x(:) - G * Ueq;
    numLower = size(core.lower.A, 1);
    evidence.MinLowerMargin = min(margins(1:numLower));
    evidence.MinUpperMargin = inf;
    if numel(margins) > numLower
        evidence.MinUpperMargin = min(margins(numLower+1:end));
    end
    if any(margins <= 0)
        return;
    end
    E = G * T - Bx;
    rowGain = sqrt(sum((E / L') .^ 2, 2));
    % Assumption 3-1 concerns the entire lower gammaL set. The upper
    % admissible region can be smaller: gammaReusable <= gammaL.
    lowerEnvelope = sqrt(cert.gammaL) * rowGain(1:numLower);
    upperEnvelope = sqrt(cert.gammaReusable) * rowGain(numLower+1:end);
    evidence.MaxExcess = max([0; lowerEnvelope - margins(1:numLower); ...
        upperEnvelope - margins(numLower+1:end)]);
    scale = max(1, max(abs(margins)));
    if evidence.MaxExcess <= max(1e-8, 100 * tolerance * scale) && ...
            cert.gammaReusable <= cert.gammaL * (1 + 1e-8) && ...
            max(real(eig(Acl' * W * Acl - cert.alphaL * W))) <= ...
            1e-8 * max(1, norm(W, 'fro'))
        status = 'verified';
    end
end

function yes = satisfies_local_reusability(core, blocked, M)
    % Proposition 5 is an existential small-gamma result, NOT verification
    % of a particular gamma or the nominal P2 law's decrease.
    m = core.dimensions.m;
    N = core.dimensions.N;
    Ueq = kron(ones(N, 1), core.target.u(:));
    lower = core.lower;
    upper = core.upper;
    lowerSlack = lower.b0 + lower.Bx * core.target.x(:) - lower.A * Ueq;
    upperSlack = upper.b0 + upper.Bx * core.target.x(:) - upper.A * Ueq;
    ThetaEq = kron(ones(N, 1), core.target.theta(:));
    gradient = lower.H * Ueq + lower.Cx * core.target.x(:) + ...
        lower.f0 - lower.Ctheta * ThetaEq;
    gradientScale = max(1, norm(lower.H * Ueq, inf) + ...
        norm(lower.Ctheta * ThetaEq, inf));
    yes = all(lowerSlack > 0) && all(upperSlack > 0) && ...
        norm(gradient, inf) <= 1e-8 * gradientScale;
    if blocked
        if isempty(M) || size(M, 1) ~= N * m
            yes = false;
            return;
        end
        M1 = kron(ones(N, 1), eye(m));
        yes = yes && norm(M * (M \ M1) - M1, 'fro') <= ...
            1e-8 * max(1, norm(M1, 'fro'));
    end
    % Full-reference P2 has im(M)=R^(N*m), hence contains im(M1).
end

function label = method_optimization_name(family)
    % Classify the selected QP or successor-value formulation.
    switch family
        case 'hierarchical'
            label = 'constrained-lower-tracking-qp';
        case 'bilevel'
            label = 'bilevel-response-sqp';
        case 'reduced'
            label = 'nominal-reduced-qp';
        case 'centralized'
            label = 'centralized-upper-qp';
        case 'exact'
            label = 'successor-value-qcqp';
        case 'feasible'
            label = 'successor-value-feasible-construction';
        otherwise
            error('BMPC:MethodSelection', 'Unknown numerical family: %s.', family);
    end
end

function status = lower_weight_status(core, n, m, tol)
    % Check the positivity assumptions on the lower tracking weights.
    status = 'not-checked';
    Q = core.lower.Q;
    R = core.lower.R;
    P = core.terminal.P;
    if n < 1 || m < 1 || ~isequal(size(Q), [n, n]) || ...
            ~isequal(size(P), [n, n]) || ~isequal(size(R), [m, m])
        return;
    end
    if symmetric_psd(Q, tol) && symmetric_psd(P, tol) && ...
            symmetric_pd(R, tol)
        status = 'verified';
    else
        status = 'violated';
    end
end

function yes = symmetric_psd(H, tol)
    yes = isnumeric(H) && isreal(H) && all(isfinite(H(:))) && ...
        norm(H - H', 'fro') <= tol * max(1, norm(H, 'fro')) && ...
        min(eig((H + H') / 2)) >= -tol * max(1, norm(H, 2));
end

function yes = symmetric_pd(H, tol)
    yes = symmetric_psd(H, tol) && ...
        min(eig((H + H') / 2)) > tol * max(1, norm(H, 2));
end

function value = field_or(s, name, default)
    value = default;
    if isstruct(s) && isfield(s, name)
        value = s.(name);
    end
end

function result = matrix_metrics(H)
    result = struct('Size', [0 0], 'Rank', NaN, 'SigmaMin', NaN, ...
        'SigmaMax', NaN, 'ConditionNumber', NaN, 'MinEigenvalue', NaN, ...
        'PositiveDefinite', false, 'SingularValues', []);
    if ~isnumeric(H) || isempty(H) || ~ismatrix(H) || ...
            ~isreal(H) || any(~isfinite(H(:))), return;
    end
    result.Size = size(H);
    s = svd(double(H));
    result.SingularValues = s;
    result.Rank = rank(H);
    result.SigmaMin = min(s);
    result.SigmaMax = max(s);
    if result.SigmaMin > 0
        result.ConditionNumber = result.SigmaMax / result.SigmaMin;
    else
        result.ConditionNumber = inf;
    end
    if size(H, 1) == size(H, 2)
        sym = (double(H) + double(H)') / 2;
        result.MinEigenvalue = min(eig(sym));
        result.PositiveDefinite = norm(double(H) - double(H)', 'fro') <= ...
            1e-8 * max(1, norm(double(H), 'fro')) && ...
            result.MinEigenvalue > 1e-12 * max(1, norm(sym, 2));
    end
end

function out = assessment(status, reason, source, scope, tolerance)
    out = struct('Status', status, 'Reason', reason, 'Source', source, ...
        'Scope', scope, 'Tolerance', tolerance, ...
        'Evidence', 'finite-precision numerical check or recorded preparation metadata');
end
