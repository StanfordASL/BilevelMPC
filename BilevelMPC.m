function law = BilevelMPC(problem, method, varargin)
    %BILEVELMPC Construct a reference-mediated MPC law for an LTI plant.
    %   law = BilevelMPC(ToyConfig(),'P2');
    %   ph  = BilevelMPC(QuadrotorConfig(),'PH');
    %   plan = law.upper(x);  step = ph.cascade(x);
    %
    %   PH       Original constrained lower-level tracking MPC.
    %   P1       Bilevel optimization through the constrained lower response.
    %   P2/P2M   Stationarity-reduced MPC, optionally reference-blocked.
    %   PC       Centralized upper-level comparator.
    %   P2h/hM   Exact successor-value QCQP (one constrained-value formulation).
    %   P2hf/hfM Feasible successor-value construction.
    %
    % A-E: equilibrium manifold, prediction, cost, constraints, stationarity.
    % F-G: lower value and certified successor-value formulations.
    % H-I: method-specific upper problem and physical feedback law.
    % U1-U3: preparation utilities; subsequent functions support these models.
    persistent pathReady
    if isempty(pathReady)
        setup_BilevelMPC();
        pathReady = true;
    end
    if nargin < 2
        error('BMPC:MethodRequired', 'Use BilevelMPC(problem,''PH'') to request one Method.');
    end
    % Preparation owners: request/schema, numerical settings, steady/terminal
    % design, and condensed controller data (in this order).
    request = bmpc_parse_request(method, varargin{:});
    bmpc_screen_problem(problem, request);
    settings = bmpc_resolve_settings(problem, request);
    analysis = bmpc_problem_analysis(problem, request.methodSpec, settings);
    runtime = bmpc_controller(problem, analysis, request.methodSpec, settings);
    try
        law = runtime.bindPublicLaw();
    catch err
        % Release prepared numerical resources if law construction fails.
        runtime.close();
        rethrow(err);
    end
    % Construction is intentionally silent: assumptions are available on
    % demand through law.diagnostics('assumptions'). Paper experiments print
    % one digest after their final problem and reference basis are prepared.

end

function runtime = bmpc_controller(problem, analysis, methodSpec, settings)
    %BMPC_CONTROLLER Prepare the finite-horizon QPs and the selected control law.
    terminalPolicy = char(problem.lower.terminalDesign.method);
    steady = analysis.steady;
    target = analysis.target;
    terminal = analysis.terminal;
    methodName = methodSpec.name;
    solverSettings = settings.stationaritySolverOptions;
    Mrequest = settings.blockingMatrix;

    %% A. Equilibrium manifold: (I - A)*x_inf - B*u_inf = 0.
    % im([Zx;Zu]) = ker([I - A, -B]), [x_inf;u_inf] = [Zx;Zu]*theta_inf.
    % All matrices here use physical state/input coordinates.
    nx = size(problem.model.A, 1);
    nu = size(problem.model.B, 2);
    N = double(problem.N);
    NU = N * nu;
    NX = N * nx;
    A = double(problem.model.A);
    B = double(problem.model.B);
    Zx = steady.Zx;
    Zu = steady.Zu;

    %% B. Prediction: X = Abar*x + Bbar*U.
    % U = [u_0;...;u_(N-1)], x_k = A^k*x + sum_j A^(k-1-j)*B*u_j.
    Abar = zeros(NX, nx);
    Bbar = zeros(NX, NU);
    % Build the block-Toeplitz prediction matrix recursively.
    Ak = eye(nx);
    for k = 1:N
        ix = (k - 1) * nx + (1:nx);
        Ak = A * Ak;
        Abar(ix, :) = Ak;
        if k > 1
            prev = (k - 2) * nx + (1:nx);
            Bbar(ix, 1:(k - 1) * nu) = A * Bbar(prev, 1:(k - 1) * nu);
        end
        Bbar(ix, (k - 1) * nu + (1:nu)) = B;
    end
    prediction = struct('N', N, 'n', nx, 'm', nu, 'Abar', Abar, 'Bbar', Bbar);
    ExtN = [zeros(nx, (N-1) * nx), eye(nx)];
    E0 = [eye(nu), zeros(nu, NU-nu)];
    INu = eye(NU);
    Zxbar = kron(eye(N), Zx);
    Zubar = kron(eye(N), Zu);

    %% C. Condensed costs: J_i = 0.5*U'*H_i*U + (C_i*x + f_i)'*U + c_i(x).
    % grad_U J_L = H_L*U + C_x*x + f0 - C_Theta*Theta.
    % Q0 weights x_0; Qbar weights x_1,...,x_(N-1) by Q, x_N by P.
    low = problem.lower;
    low.cost.P = terminal.P;
    % Include terminal input terms Cu*u_(N-1) when specified.
    terminalRows = struct('A', terminal.Hf, 'b', terminal.hf);
    if strcmp(terminalPolicy, 'dare-given-polytope') && isfield(low.constraints.terminal, 'Cu')
        terminalRows.Cu = low.constraints.terminal.Cu;
    end
    low.constraints.terminal = terminalRows;
    if isfield(low.constraints, 'terminalSeed')
        % terminalSeed defines the terminal-set design, not an online constraint.
        low.constraints = rmfield(low.constraints, 'terminalSeed');
    end
    up = problem.upper;
    layers = {low, up};
    costs = cell(1, 2);
    Apre = [eye(nx); Abar(1:(N-1) * nx, :)];
    Bpre = [zeros(nx, NU); Bbar(1:(N-1) * nx, :)];
    Bterminal = ExtN * Bbar;
    Aterminal = ExtN * Abar;
    for layerIndex = 1:2
        cost = layers{layerIndex}.cost;
        Q = double(cost.Q);
        Q = 0.5 * (Q + Q.');
        R = double(cost.R);
        R = 0.5 * (R + R.');
        P = double(cost.P);
        P = 0.5 * (P + P.');
        Q0 = double(bmpc_optional_field(cost, 'Q0', zeros(nx)));
        Q0 = 0.5 * (Q0 + Q0.');
        xt = bmpc_controller_cost_vector(cost, 'referenceState', zeros(nx, 1));
        xf = bmpc_controller_cost_vector(cost, 'terminalReferenceState', xt);
        ut = bmpc_controller_cost_vector(cost, 'referenceInput', zeros(nu, 1));
        terminalLinear = bmpc_controller_cost_vector(cost, 'terminalLinear', zeros(nx, 1));
        linearU = bmpc_controller_cost_vector(cost, 'linearU', zeros(NU, 1));
        stageLinear = bmpc_stage_linear_cost(cost, nx, nu);
        linearX = repmat(stageLinear.x, N, 1);
        linearXNext = repmat(stageLinear.xNext, N, 1);
        linearInput = repmat(stageLinear.u, N, 1);

        Qbar = blkdiag(kron(eye(N - 1), Q), P);
        Rbar = kron(eye(N), R);
        Xtarget = [repmat(xt, N-1, 1); xf];
        Utarget = repmat(ut, N, 1);

        H = Bbar.' * Qbar * Bbar + Rbar;
        H = 0.5 * (H + H.');
        Fx = Bbar.' * Qbar * Abar;
        f0 = -Bbar.' * Qbar * Xtarget - Rbar * Utarget + Bterminal.' * terminalLinear + linearU + Bpre.' * linearX + Bbar.' * linearXNext + linearInput;
        Y = Q0 + Abar.' * Qbar * Abar;
        Y = 0.5 * (Y + Y.');
        linearAtX = Apre.' * linearX + Abar.' * linearXNext + Aterminal.' * terminalLinear;
        % The state-only quadratic term includes Q0 exactly once.
        stateLinear = linearAtX - Abar.' * Qbar * Xtarget;
        constant = 0.5 * (Xtarget.' * Qbar * Xtarget + Utarget.' * Rbar * Utarget);
        % The gradient with respect to U contains Cx*x.
        costQP = struct('H', H, 'Cx', Fx, 'f0', f0, 'Y', Y, ...
            'stateLinear', stateLinear, 'constant', constant, ...
            'Qbar', Qbar, 'Rbar', Rbar, 'Q', Q, 'R', R, ...
            'referenceState', xt, 'referenceInput', ut, ...
            'stageLinear', stageLinear, 'linearAtX', linearAtX);
        if layerIndex == 1
            % Lower tracking reference enters the input gradient as -C_Theta*Theta.
            costQP.Ctheta = Bbar.' * Qbar * Zxbar + Rbar * Zubar;
        end
        costs{layerIndex} = costQP;
    end
    lowerQP = costs{1};
    upperQP = costs{2};
    H_L = lowerQP.H;
    C_x = lowerQP.Cx;
    C_Theta = lowerQP.Ctheta;
    H_U = upperQP.H;
    C_U = upperQP.Cx;
    c_U = upperQP.f0;
    assert(all(isfinite([H_L(:); C_x(:); C_Theta(:); H_U(:); C_U(:); c_U(:)])), 'BMPC:TrackingCore', 'Inconsistent lower/upper horizon QP matrices.');

    %% D. Physical inequalities: G_i*U <= b_i0 + B_ix*x, i = L,U.
    % C_x*x_(k+1) + C_u*u_k <= c gives G_k = C_x*Bbar_k + C_u*E_k.
    % Terminal rows use Hf*x_N + Cu*u_(N-1) <= hf; preserve row order.
    lowerQP = bmpc_controller_constraint_rows(prediction, low.constraints, lowerQP);
    upperQP = bmpc_controller_constraint_rows(prediction, up.constraints, upperQP);

    %% E. Lower stationarity: U = D_L*x + T_L*Theta - H_L\f0.
    % D_L = -H_L\C_x, T_L = H_L\C_Theta, and
    % Theta = C_Theta\(H_L*U + C_x*x + f0) when this map is invertible.
    % PH/P1 retain constrained lower tracking; PC chooses physical U.
    referenceInvertible = rcond(C_Theta) >= 1e-12;
    requiresInverse = methodSpec.requiresInverse;
    if requiresInverse && ~referenceInvertible
        error('BilevelMPC:SingularReferenceMap', 'This Method requires a numerically invertible C_Theta.');
    end
    T_L = H_L \ C_Theta;
    D_L = -(H_L \ C_x);
    recoverTheta = [];
    if referenceInvertible
        recoverTheta = @(U, x)C_Theta \ (H_L * U + C_x * x + lowerQP.f0);
    end

    % Collect the condensed matrices for the lower and upper problems.
    compiledCore = assemble_canonical_core();

    %% F1. Local Lyapunov certificate: V_L(e) = e'*W*e.
    % Verify Acl'*W*Acl <= alpha_L*W and the physical level set V_L <= gamma.
    needsStability = methodSpec.stabilizing;
    isExact = methodSpec.exact;
    isFeasible = methodSpec.feasible;
    isLocal = strcmp(terminalPolicy, 'dare-given-polytope');
    cert = [];
    Wv = 0.5 * terminal.P;
    valueKind = 'uncertified-quadratic';
    stability = struct('enabled', needsStability, 'alpha', settings.requestedAlpha, ...
        'gamma', settings.requestedGamma, 'solver', 'common-successor-value', ...
        'tol', 50 * solverSettings.ConstraintTolerance * max(1, settings.requestedGamma));
    if settings.autoGammaRequested && ~isLocal && ~analysis.localProofEligible
        error('BMPC:GammaAutoUnavailable', ...
            'Gamma=auto needs a supported local LQR proof; specify a numeric Gamma for this terminal problem.');
    end
    if settings.autoGammaRequested && methodSpec.blocked
        steadyBasis = kron(ones(N, 1), eye(nu));
        projected = Mrequest * (Mrequest \ steadyBasis);
        assert(norm(steadyBasis - projected, 'fro') <= ...
            1e-8 * max(1, norm(steadyBasis, 'fro')), ...
            'BMPC:GammaAutoReferenceSpan', ...
            'Gamma=auto for a blocked method requires the constant-reference subspace in im(M).');
    end
    if isLocal || analysis.localProofEligible
        % A local LQR proof may also be attached to a nominal or nonlocal
        % invariant-terminal law for diagnostics. This NEVER changes its
        % constrained lower-value / Exact / HF numerical solver route.
        % For row a*e<=margin, gamma<=margin^2/(a*(W\a')).
        proofPolicy = struct('required', isLocal && needsStability, ...
            'eligible', analysis.localProofEligible, ...
            'verifySelectedRegion', needsStability, ...
            'alpha', settings.requestedAlpha, 'gamma', settings.requestedGamma, ...
            'autoGammaRequested', settings.autoGammaRequested, ...
            'constraintTolerance', solverSettings.ConstraintTolerance, ...
            'verbose', solverSettings.Verbose);
        proof = bmpc_prepare_local_lyapunov(compiledCore, problem.upper.constraints, proofPolicy);
        cert = proof.certificate;
        if isLocal
            % Local-terminal methods use the quadratic lower value.
            % Invariant-terminal certificates are supplementary diagnostics.
            stability = proof.stability;
            Wv = proof.valueMatrix;
            valueKind = proof.valueKind;
        elseif settings.autoGammaRequested
            % Gamma=auto resolves a level without changing the solver route.
            % Do not import the local-quadratic valueKind into constrained G.
            stability.gamma = proof.stability.gamma;
            stability.tol = proof.stability.tol;
        end
        % One ownership boundary: BilevelMPC registers the accepted proof.
        if ~isempty(cert)
            compiledCore.local = struct('certificate', cert);
        end
    end

    %% F2. Original lower QP: U_L*(x,Theta) = argmin J_L(U;x,Theta).
    % Solve under G_L*U <= b_L(x); PH, P1, and law.lower share this QP.
    lowerOptions = struct( ...
        'LinearTolerance', max(1e-8, solverSettings.ConstraintTolerance), ...
        'KKTTolerance', max(1e-8, solverSettings.OptimalityTolerance));
    lowerQPService = BmpcService_QP_OriginalLower(compiledCore, lowerOptions);
    % Single external original-QP service for PH, P1, and law.lower.

    %% F3. Lower value: local quadratic V_L or constrained fixed-reference QP.
    VL = @(x)lqr_value(x, target.x, Wv);
    simulation = struct('valueAtState', VL, 'valueKind', valueKind, ...
        'alpha', stability.alpha, 'gamma', stability.gamma, 'equilibrium', target.x);
    % For invariant-terminal MPC, use the constrained lower-QP value service.
    if ~isLocal && ~needsStability
        valueCore = bmpc_controller_deviation_core(compiledCore, target);
        valueOptions = bmpc_solver_options();
        fixedReferenceModel = bmpc_fixed_reference_lower_model(valueCore, valueOptions, lowerQPService);
        valueService = BmpcService_Value_FixedReference(fixedReferenceModel);
        simulation.valueAtState = @(x)valueService.evaluateLowerValue(x(:) - target.x(:));
        simulation.valueKind = 'constrained-lower-value-upper';
    end

    %% G. Successor value: exact QCQP (P2h) or feasible construction (P2hf).
    % e = x - x_inf, v = U - Ueq, e+ = A*e + B*E0*v.
    % V_L(e+) = min_w J_L(w;e+) subject to G_L*w <= b_L(e+).
    % Enforce J_L(w;e+) <= alpha*V_L(e) together with physical inequalities.
    % P2h jointly optimizes (z,w); P2hf constructs a certified feasible point.
    successorValueService = [];
    if needsStability
        successorSettings = settings.successorValue;
        o = bmpc_successor_numerical_options(successorSettings, target, isExact);
        % J_L(w;e)=0.5*w'*H_L*w+(C_x*e)'*w+0.5*e'*Y_Lmod*e (initial Q_L once).
        valueCore = bmpc_controller_deviation_core(compiledCore, target);
        % D_L is already prepared in Section E and retained by valueCore.
        H_L = valueCore.lower.H;
        C_x = valueCore.lower.Cx;
        Q_L = valueCore.lower.Q;
        R_L = valueCore.lower.R;
        Y_Lmod = valueCore.lowerValue.modifiedLowerY;
        Vmatrix = Y_Lmod - C_x.' * (H_L \ C_x);
        Vmatrix = 0.5 * (Vmatrix + Vmatrix.');
        certificate = struct('P', Vmatrix, 'rho', 2 * stability.gamma);

        % Inclusion: max_(e'*Vmatrix*e<=rho) L_i*e = sqrt(rho)*||L_i/Lchol'|| <= rhs_i.
        G_L = valueCore.lower.A;
        B_Lx = valueCore.lower.Bx;
        b_L0 = valueCore.lower.b0;
        G_U = valueCore.upper.A;
        B_Ux = valueCore.upper.Bx;
        b_U0 = valueCore.upper.b0;
        G = [G_L; G_U];
        Gx = [B_Lx; B_Ux];
        g0 = [b_L0; b_U0];
        L = chol(Vmatrix, 'lower');
        LM = [G_L * D_L - B_Lx; G * D_L - Gx];
        rhs = [b_L0; g0];
        ratio = max(sqrt(certificate.rho) * sqrt(sum((LM / L.') .^ 2, 2)) ./ rhs);
        if ~isfinite(ratio) || ratio > 1 + 1e-9
            error('BMPC:SuccessorValueRegion', ...
                'The selected decrease region is not certified at the chosen equilibrium (ratio %.6g).', ratio);
        end

        % Terminal decrease: P-Acl'*P*Acl-Q_L-K'*R_L*K >= 0.
        P = terminal.P;
        K = terminal.K;
        Acl = terminal.Acl;
        decrease = P - Acl.' * P * Acl - Q_L - K.' * R_L * K;
        decreaseMin = min(eig(0.5 * (decrease + decrease.')));
        if decreaseMin < -1e-7
            error('BMPC:SuccessorValueDecrease', 'Terminal DARE decrease failed.');
        end

        % Both formulations use the original fixed-reference lower QP.
        % P2h evaluates its value directly; P2hf prepares feasible-value data.
        fixedReferenceModel = bmpc_fixed_reference_lower_model(valueCore, o, lowerQPService);
        % Select the lower-value evaluator once during preparation.
        % Exact uses the original constrained QP; HF uses the verified map
        % with its mandatory canonical-QP fallback.
        valueEvaluator = [];
        if isExact
            % Exact numerical assets are prepared by their own Method class.
            % The QCQP settings become part of the prepared successor model.
            [fixedReferenceModel, valueEvaluator] = ...
                BmpcService_Method_P2h.prepareResources(fixedReferenceModel, settings.qcqpOptions);
        end
        basis = INu;
        if methodSpec.blocked
            basis = Mrequest;
        end
        successorProgram = bmpc_controller_successor_coordinates( ...
            fixedReferenceModel, valueCore, basis, ~methodSpec.blocked, isFeasible, isExact);

        % P2hf prepares the nominal endpoint, local value map, and feasible anchor.
        anchorSolver = [];
        if isFeasible
            successorProgram.nominalBlocked = BmpcService_QP_NominalPlan.prepare(successorProgram.view, o);
            [successorProgram, anchorSolver] = BmpcService_Method_P2hf.prepareResources( ...
                valueCore, successorProgram, successorSettings.offline);
            valueEvaluator = anchorSolver;
        end
        % Only the HF anchor is owned/closed here; exact borrows its lower QP.
        successorValueService = BmpcService_Value_Successor( ...
            successorProgram, valueEvaluator, anchorSolver, ...
            kron(ones(N, 1), target.u(:)), kron(ones(N, 1), target.theta(:)), ...
            certificate, ratio, decreaseMin);
        simulation.valueAtState = @(x)successorValueService.evaluateLowerValue(x(:) - target.x(:));
        simulation.valueKind = 'constrained-lower-value';
        if isLocal && isExact
            simulation.valueAtState = VL;
            simulation.valueKind = 'local-quadratic';
        end
        simulation.gamma = successorValueService.certificate.rho / 2;
    end

    %% H. Upper MPC: PH, P1, P2/P2M, PC, P2h/P2hM, P2hf/P2hfM.
    % PH: U_L*(x,Theta_s); P1: min_Theta J_U(U_L*(x,Theta);x).
    % P2/P2M: Theta = M*Xi, U = D_L*x + H_L\(C_Theta*M)*Xi - H_L\f0.
    % P2 has M = I; P2M uses a full-column-rank reference basis M.
    % PC directly optimizes physical U. Stabilizing variants use Section G.
    solverHessian = struct('H', [], 'Coordinates', 'not-applicable', ...
        'Role', 'nominal quadratic objective');
    % Reference blocking changes the subspace im(M), not the lower MPC.
    % Exact QCQP options have one owner: successorValueService.model.
    % External prepared-QP repository: P2/P2M in reference space, PC in U.
    nominalQPRepository = [];
    if any(strcmp(methodSpec.family, {'reduced', 'centralized'}))
        nominalQPRepository = BmpcService_QP_NominalRepository(compiledCore, lowerOptions, ...
            @bmpc_controller_nominal_view);
    end
    % Local-domain proof is owned by the compiled core; do not pass a copy
    % into the selected Method. The two preparation routes must agree.
    if needsStability
        assert((~isLocal || ~isempty(cert)) && ...
            (isempty(cert) || (isfield(compiledCore, 'local') && ...
            isequal(compiledCore.local.certificate, cert))), ...
            'BMPC:LocalCertificate', ...
            'The local certificate must agree with its compiled-core owner.');
    end
    switch methodName
        case 'PH'
            methodService = BmpcService_Method_PH( ...
                compiledCore, lowerQPService, kron(ones(N, 1), steady.theta(:)), ...
                recoverTheta, solverSettings.ConstraintTolerance);
        case 'P1'
            methodService = BmpcService_Method_P1( ...
                compiledCore, lowerQPService, recoverTheta, solverSettings);
        case {'P2', 'P2M'}
            % P2 is the full-reference case M=I of P2M.
            basis = INu;
            if methodSpec.blocked
                basis = Mrequest;
            end
            preparedPlan = nominalQPRepository.reduced(basis);
            solverHessian.H = preparedPlan.view.H;
            % The QP decision variable is Xi, with Theta=M*Xi.
            solverHessian.Coordinates = 'reference-Xi';
            methodService = BmpcService_Method_P2( ...
                compiledCore, nominalQPRepository, preparedPlan, recoverTheta);
        case 'PC'
            preparedPlan = nominalQPRepository.central();
            solverHessian.H = compiledCore.upper.H;
            solverHessian.Coordinates = 'full-input';
            methodService = BmpcService_Method_PC(compiledCore, preparedPlan, recoverTheta);
        case {'P2h', 'P2hM'}
            methodService = BmpcService_Method_P2h( ...
                compiledCore, successorValueService, methodSpec);
            % Whiten only the upper decision block of the joint QCQP.
            solverHessian.H = eye(successorValueService.model.r);
            solverHessian.Coordinates = 'whitened-deviation-input before state-dependent SQP scaling';
            solverHessian.Role = 'exact joint QCQP: identity upper block, unregularized lower-value witness';
        case {'P2hf', 'P2hfM'}
            methodService = BmpcService_Method_P2hf( ...
                compiledCore, successorValueService, methodSpec);
            solverHessian.Coordinates = 'not-a-single-QP';
            solverHessian.Role = 'feasible construction: no single fixed solver Hessian';
        otherwise
            error('BMPC:MethodSelection', 'Unsupported stationarity Method: %s.', methodName);
    end

    %% I. Public feedback law: upper planning, lower tracking, physical application.
    % The runtime owns accepted Result publication and the 15-field schema.
    localSolverProof = [];
    if isLocal
        localSolverProof = cert;
    end
    % Optional invariant-policy LQR proof does not relabel the G solver.
    theorySource = bmpc_prepare_theory_source(steady, terminal, solverHessian, ...
        stability, solverSettings, successorValueService, localSolverProof);
    decreaseSettings = struct('Alpha', stability.alpha, 'Gamma', stability.gamma, ...
        'Enforced', logical(needsStability), 'GammaSource', settings.gammaSource);
    % Read-only reporting metadata, distinct from the settings that impose
    % a constraint. Nominal Alpha/Gamma only label rollout diagnostics;
    % stabilized Alpha additionally enters the successor-value constraint.
    evaluationSettings = struct('Alpha', simulation.alpha, ...
        'Gamma', simulation.gamma, 'ValueKind', simulation.valueKind, ...
        'DecreaseEnforced', logical(needsStability), ...
        'Purpose', 'rollout-diagnostics');
    publicMetadata = struct('terminalPolicy', terminalPolicy, ...
        'blockingMatrix', Mrequest, 'simulation', simulation, ...
        'decreaseSettings', decreaseSettings, ...
        'evaluationSettings', evaluationSettings, 'theorySource', theorySource);
    runtime = BmpcService_Runtime_Executor( ...
        methodSpec, compiledCore, lowerQPService, methodService, ...
        solverSettings.ConstraintTolerance, publicMetadata);

    %% Utilities -- supporting calculations (not additional formulation sections).

    %% U1. Canonical physical QP coefficients from Sections B-E.
    function core = assemble_canonical_core()
        % Compile immutable prediction, cost, inequality, and stationarity data.
        core = struct('schema', 'BMPC-CanonicalCore-v2', ...
            'coordinateFrame', 'physical', ...
            'prediction', prediction, 'lower', lowerQP, 'upper', upperQP);
        core.dimensions = struct('n', nx, 'm', nu, 'N', N, 'nU', NU, 'nX', NX);
        core.plant = struct('A', A, 'B', B, 'E0', E0);
        core.steady = struct('Zx', Zx, 'Zu', Zu, 'theta', steady.theta(:), ...
            'x', steady.x(:), 'u', steady.u(:));
        core.target = struct('x', target.x(:), 'u', target.u(:), 'theta', target.theta(:));
        core.terminal = struct('P', terminal.P, 'K', terminal.K, 'Acl', terminal.Acl, ...
            'Hf', terminal.Hf, 'hf', terminal.hf, 'method', terminal.method);
        core.stationarity = struct('D', D_L, 'T', T_L);
        core.sampleTime = NaN;
        if isfield(problem, 'SampleTime')
            core.sampleTime = problem.SampleTime;
        end
        core.inputBounds = struct('min', double(low.constraints.bounds.uMin(:)), ...
            'max', double(low.constraints.bounds.uMax(:)));
        % The lower and upper QPs retain all physical inequality rows.
        % The modified lower value uses Q_L for the initial-state term.
        Q0_L = double(bmpc_optional_field(low.cost, 'Q0', zeros(nx)));
        core.lowerValue = struct('modifiedLowerY', lowerQP.Y + lowerQP.Q - Q0_L);
    end

    %% U2. Deviation coordinates for the successor-value problem.
    function d = bmpc_controller_successor_coordinates(fixedReferenceData, devCore, inputBasis, isFull, feasible, exact)
        % Let e=x-x_inf and v=U-U_inf. Construct the reduced successor QP.
        numericalOptions = fixedReferenceData.options;
        % The deviation gain has one owner: devCore.stationarity.D.
        deviationGain = devCore.stationarity.D;
        lowerDeviationQP = devCore.lower;
        jointG = [devCore.lower.A; devCore.upper.A];
        jointGx = [devCore.lower.Bx; devCore.upper.Bx];
        jointb0 = [devCore.lower.b0; devCore.upper.b0];
        if isFull
            M = eye(NU);
            T = eye(NU);
        else
            M = bmpc_controller_reference_orth(inputBasis);
            T = bmpc_controller_reference_orth(lowerDeviationQP.H \ (lowerDeviationQP.Ctheta * M));
        end
        r = size(T, 2);
        assert(r == size(M, 2), 'BMPC:Basis', 'Blocked input map lost rank.');
        assert(strcmp(devCore.coordinateFrame, 'deviation'), 'BMPC:Coordinates', ...
            'Successor-value preparation requires a deviation core.');
        view = bmpc_controller_nominal_view(devCore, T, deviationGain, 'successor-value');
        view.decisionCoordinates = 'deviation-input-orthonormal';
        F = B * E0 * T;
        Ax = A + B * E0 * deviationGain;
        Ar = view.A;
        Exr = -view.affine.Bx;
        % Recover ThetaGain from C_Theta*ThetaGain = H_L*T in deviation coordinates.
        EM = lowerDeviationQP.H \ (lowerDeviationQP.Ctheta * M);
        ThetaGain = M * (EM \ T);
        residual = norm(lowerDeviationQP.Ctheta * ThetaGain - lowerDeviationQP.H * T, inf) / ...
            max(1, norm(lowerDeviationQP.H * T, inf));
        assert(isfinite(residual) && residual < 1e-9, ...
            'BMPC:ReferenceGain', 'Reference reconstruction is inaccurate.');
        % Prepare the feedback gain once for the successor hot path.
        % Fixed-reference lower values do not own this extra field.
        d = fixedReferenceData;
        d.DL = deviationGain;
        d.M = M;
        d.coordinateFrame = 'deviation';
        d.decisionCoordinates = view.decisionCoordinates;
        d.T = T;
        d.r = r;
        d.F = F;
        d.Ax = Ax;
        d.Ar = Ar;
        d.Exr = Exr;
        d.Hred = view.H;
        d.ThetaGain = ThetaGain;
        d.view = view;
        d.x0 = numericalOptions.InitialState(:);
        d.alpha = numericalOptions.Alpha;
        if feasible
            % Original rows: G*U <= b0 + B_x*e. HF caches the residual
            % G*U + E*e - b0 <= 0 with E = -B_x (not a second RHS Bx).
            % Preserve original physical row order for endpoint/segment checks.
            d.hfInputRows = struct('A', jointG, 'E', -jointGx, 'b0', jointb0);
            % The endpoint witness W obeys the original lower-QP inequalities:
            % G_W*W + E_W*y <= h_W at the successor state y.
            GW = lowerDeviationQP.A;
            EW = -lowerDeviationQP.Bx;
            hW = lowerDeviationQP.b0;
            Y_mod = devCore.lowerValue.modifiedLowerY;
            H_lower = lowerDeviationQP.H;
            C_x_lower = lowerDeviationQP.Cx;
            HF = [F' * Y_mod * F, F' * C_x_lower'; C_x_lower * F, H_lower];
            HF = (HF + HF') / 2;
            order = 1:size(GW, 1);
            d.GW = GW;
            d.EW = EW;
            d.hW = hW;
            d.HF = HF;
            d.AF = [Ar, zeros(size(Ar, 1), NU); EW(order, :) * F, GW(order, :)];
            d.bF = [[lowerDeviationQP.b0; devCore.upper.b0]; hW(order)];
            d.EF = [Exr; EW(order, :) * Ax];
            d.fF = [F' * Y_mod * Ax; C_x_lower * Ax];
        end
        if exact
            d.exact = bmpc_exact_assets(d);
        end
    end

end

%% U3. Local LQR certificate: original physical equations and level-set bounds.
% V_L(e)=e'*W*e, Acl=A-B*K, alphaL=max eig(Acl'*P*Acl,P).
% gammaReusable=min(gammaInput,gammaLowerTerminal,gammaUpperStage).
function proof = bmpc_prepare_local_lyapunov(proofCore, proofUpperConstraints, policy)
    %BMPC_PREPARE_LOCAL_LYAPUNOV Compute the central F1 local proof; never edit the core.
    % The caller owns eligibility, policy selection and registration in core.local.
    % Inputs: canonical physical core, canonical upper physical constraints,
    % prepared policy (required, eligible, alpha, gamma, constraintTolerance, verbose).
    % Output: one preparation result with certificate, stability, valueMatrix, valueKind.
    requiredFields = {'required', 'eligible', 'verifySelectedRegion', 'alpha', 'gamma', ...
        'autoGammaRequested', 'constraintTolerance', 'verbose'};
    assert(isstruct(policy) && isscalar(policy) && ...
        all(isfield(policy, requiredFields)), 'BMPC:LocalProofPolicy', ...
        'Local proof preparation requires a complete explicit policy.');
    assert(strcmp(proofCore.coordinateFrame, 'physical'), 'BMPC:LocalProofCoordinates', ...
        'Local LQR proof preparation accepts only the canonical physical core.');
    nx = proofCore.dimensions.n;
    nu = proofCore.dimensions.m;
    N = proofCore.dimensions.N;
    A = proofCore.plant.A;
    B = proofCore.plant.B;
    proofRequired = policy.required;
    proofEligible = policy.eligible;
    % Stabilizing methods require a certified positive-definite local value.
    % Nominal methods may be used without this local certificate.
    proofCertificate = [];
    if proofRequired
        proofCertificate = certify_lqr_region(proofCore, proofUpperConstraints);
    elseif proofEligible
        try
            proofCertificate = certify_lqr_region(proofCore, proofUpperConstraints);
        catch err
            % An unavailable local certificate does not invalidate nominal MPC.
            expected = {'BMPC:LocalProofNoncontractive', 'BMPC:LocalProofTerminal', ...
                'BMPC:LocalProofUpper', 'BMPC:LocalProofLower', ...
                'BMPC:LQRRegionScope'};
            if ~any(strcmp(err.identifier, expected))
                rethrow(err);
            end
            proofCertificate = [];
        end
    end
    if ~isempty(proofCertificate) && (~isfinite(proofCertificate.gammaReusable) || ...
            proofCertificate.gammaReusable <= 0 || min(eig(proofCertificate.valueMatrix)) <= 0)
        proofCertificate = [];
    end
    if proofRequired && isempty(proofCertificate)
        error('BMPC:LQRRegionScope', 'No positive-definite local Lyapunov certificate is available.');
    end

    % Any available local LQR proof is also used to validate the selected
    % h/hf Alpha/Gamma at construction (including invariant-terminal laws).
    % If the optional local proof is absent, the successor-feasibility
    % ellipsoid is checked independently in Section G, but no Theorem-4
    % local reusability claim is inferred from that check alone.
    requestedAlpha = policy.alpha;
    verifySelectedRegion = proofRequired || ...
        (policy.verifySelectedRegion && ~isempty(proofCertificate));
    if verifySelectedRegion && requestedAlpha + 1e-12 < proofCertificate.alphaL
        error('BMPC:LQRDecreaseRate', 'Alpha is smaller than the certified local alphaL.');
    end
    gammaRequested = policy.gamma;
    if policy.autoGammaRequested && isempty(proofCertificate)
        error('BMPC:GammaAutoUnavailable', ...
            'Gamma=auto requires an independently verified local LQR certificate; specify a numeric Gamma otherwise.');
    end
    if ~isempty(proofCertificate)
        if isnan(gammaRequested)
            gammaRequested = proofCertificate.gammaReusable;
        end
        if verifySelectedRegion
            assert(gammaRequested <= proofCertificate.gammaReusable * (1 + 1e-12), 'BMPC:LQRRegionScope', ...
                'Gamma exceeds the independently certified reusable local value level.');
        end
    end
    proofStability = struct('enabled', proofRequired, 'alpha', requestedAlpha, 'solver', 'fmincon-sqp-qcqp', ...
        'gamma', gammaRequested, 'tol', 50 * policy.constraintTolerance * max(1, gammaRequested));
    proofValueMatrix = 0.25 * (proofCore.terminal.P + proofCore.terminal.P.');
    proofValueKind = 'uncertified-quadratic';
    if ~isempty(proofCertificate)
        proofValueMatrix = 0.5 * (proofCertificate.valueMatrix + proofCertificate.valueMatrix');
        proofValueKind = 'local-quadratic';
        if policy.verbose
            fprintf('[Stationarity/LQR] n=%d, m=%d, N=%d, alphaL=%.4f, gammaL=%.4f, reusable gamma=%.4f.\n', ...
                nx, nu, N, proofCertificate.alphaL, proofCertificate.gammaL, proofCertificate.gammaReusable);
        end
    end
    % Result is immutable preparation data: registration occurs only in BilevelMPC.
    proof = struct('certificate', proofCertificate, 'stability', proofStability, ...
        'valueMatrix', proofValueMatrix, 'valueKind', proofValueKind);

    function lqrCertificate = certify_lqr_region(proofCore, proofUpperConstraints)
        %CERTIFY_LQR_REGION Find an ellipsoid satisfying the lower MPC constraints.
        % V_L(e)=e'*W*e and V_L(Acl*e)<=alpha_L*V_L(e).
        K_lqr = proofCore.terminal.K;
        P_lqr = 0.5 * (proofCore.terminal.P + proofCore.terminal.P');
        W_lqr = 0.5 * P_lqr;
        Acl_lqr = A - B * K_lqr;
        alphaL = max(real(eig(Acl_lqr' * P_lqr * Acl_lqr, P_lqr)));
        if alphaL >= 1
            error('BMPC:LocalProofNoncontractive', ...
                'The DARE closed loop is not contractive in the P metric.');
        end
        inputMargin = min(proofCore.target.u(:) - proofCore.inputBounds.min(:), ...
            proofCore.inputBounds.max(:) - proofCore.target.u(:));
        gammaInput = inf;
        limitingStage = NaN;
        limitingInput = NaN;
        F_lqr = eye(nx);
        for stageIdx = 0:N - 1
            L_lqr = -K_lqr * F_lqr;
            for inputIdx = 1:nu
                levelCandidate = ellipsoid_level(L_lqr(inputIdx, :), inputMargin(inputIdx), W_lqr);
                if levelCandidate < gammaInput
                    gammaInput = levelCandidate;
                    limitingStage = stageIdx;
                    limitingInput = inputIdx;
                end
            end
            F_lqr = Acl_lqr * F_lqr;
        end
        Af = proofCore.terminal.Hf;
        bf = proofCore.terminal.hf;
        gammaTerminal = inf;
        limitingTerminalRow = NaN;
        if ~isempty(Af)
            terminalMargin = bf - Af * proofCore.target.x;
            assert(all(terminalMargin > 0), 'BMPC:LocalProofTerminal', ...
                'Terminal constraints must strictly contain the target equilibrium.');
            terminalRows = Af * (Acl_lqr ^ N);
            for inputIdx = 1:size(terminalRows, 1)
                levelCandidate = ellipsoid_level(terminalRows(inputIdx, :), terminalMargin(inputIdx), W_lqr);
                if levelCandidate < gammaTerminal
                    gammaTerminal = levelCandidate;
                    limitingTerminalRow = inputIdx;
                end
            end
        end
        % Certify EVERY original lower physical inequality, including
        % next-state stage rows for invariant-terminal MPC. The canonical
        % physical rows already encode input and terminal inequalities.
        Ueq = kron(ones(N, 1), proofCore.target.u(:));
        Ugain = zeros(N * nu, nx);
        F_lqr = eye(nx);
        for stageIdx = 0:N - 1
            rows = stageIdx * nu + (1:nu);
            Ugain(rows, :) = -K_lqr * F_lqr;
            F_lqr = Acl_lqr * F_lqr;
        end
        physicalRows = proofCore.lower.A * Ugain - proofCore.lower.Bx;
        lowerMargin = proofCore.lower.b0 + proofCore.lower.Bx * proofCore.target.x - ...
            proofCore.lower.A * Ueq;
        assert(all(lowerMargin > 0), 'BMPC:LocalProofLower', ...
            'All lower physical inequalities must strictly contain the target.');
        gammaLowerPhysical = inf;
        limitingLowerPhysicalRow = NaN;
        for rowIdx = 1:numel(lowerMargin)
            levelCandidate = ellipsoid_level(physicalRows(rowIdx, :), lowerMargin(rowIdx), W_lqr);
            if levelCandidate < gammaLowerPhysical
                gammaLowerPhysical = levelCandidate;
                limitingLowerPhysicalRow = rowIdx;
            end
        end
        Q_lqr = proofCore.lower.Q;
        R_lqr = proofCore.lower.R;
        lqrCertificate = struct('P', P_lqr, 'K', K_lqr, 'Acl', Acl_lqr, 'valueMatrix', W_lqr, 'Q0', Q_lqr, ...
            'alphaL', alphaL, 'betaLower', min(eig(W_lqr)), ...
            'betaUpper', max(eig(W_lqr)), 'gammaInput', gammaInput, ...
            'gammaLowerTerminal', gammaTerminal, ...
            'gammaLowerPhysical', gammaLowerPhysical, ...
            'gammaL', min([gammaInput, gammaTerminal, gammaLowerPhysical]), ...
            'limitingStage', limitingStage, 'limitingInput', limitingInput, ...
            'limitingTerminalRow', limitingTerminalRow, ...
            'limitingLowerPhysicalRow', limitingLowerPhysicalRow, ...
            'dareResidualNorm', norm(Acl_lqr' * P_lqr * Acl_lqr - P_lqr + Q_lqr + K_lqr' * R_lqr * K_lqr, 'fro'));
        lqrCertificate.gammaUpperStage = upper_stage_lqr_level(proofCore, proofUpperConstraints, lqrCertificate);
        lqrCertificate.gammaReusable = min(lqrCertificate.gammaL, lqrCertificate.gammaUpperStage);
    end

    function gamma = upper_stage_lqr_level(proofCore, proofUpperConstraints, lqrCertificate)
        %UPPER_STAGE_LQR_LEVEL Maximal LQR level satisfying upper stage bounds.
        upperRows = proofUpperConstraints;
        Cstage = zeros(0, nx);
        dstage = zeros(0, 1);
        if isfield(upperRows, 'bounds')
            stateBounds = upperRows.bounds;
            I_nx = eye(nx);
            if isfield(stateBounds, 'xMax')
                boundVector = stateBounds.xMax(:);
                finiteRows = isfinite(boundVector);
                Cstage = [Cstage; I_nx(finiteRows, :)];
                dstage = [dstage; boundVector(finiteRows)];
            end
            if isfield(stateBounds, 'xMin')
                boundVector = stateBounds.xMin(:);
                finiteRows = isfinite(boundVector);
                Cstage = [Cstage; -I_nx(finiteRows, :)];
                dstage = [dstage; -boundVector(finiteRows)];
            end
        end
        if isfield(upperRows, 'stage')
            st = upperRows.stage;
            Cstage = [Cstage; st.Cx];
            dstage = [dstage; st.c(:)];
        end
        Acl_lqr = lqrCertificate.Acl;
        W_lqr = lqrCertificate.valueMatrix;
        stageMargin = dstage - Cstage * proofCore.target.x;
        assert(all(stageMargin > 0), 'BMPC:LocalProofUpper', ...
            'Upper stage constraints must strictly contain the target equilibrium.');
        gamma = inf;
        F_lqr = eye(nx);
        for stageIdx = 1:N
            F_lqr = Acl_lqr * F_lqr;
            projectedRows = Cstage * F_lqr;
            for rowIdx = 1:numel(stageMargin)
                gamma = min(gamma, ellipsoid_level(projectedRows(rowIdx, :), stageMargin(rowIdx), W_lqr));
            end
        end
    end
end

function gamma = ellipsoid_level(row, margin, W)
    gainSquared = real(row * (W \ row'));
    if gainSquared <= 100 * eps
        gamma = inf;
    else
        gamma = margin ^ 2 / gainSquared;
    end
end


function o = bmpc_successor_numerical_options(successorSettings, target, isExact)
    % Express a supplied physical initial guess relative to the equilibrium.
    o = successorSettings.numericalOptions;
    if isempty(successorSettings.physicalInitialState)
        o.InitialState = zeros(numel(target.x), 1);
    else
        o.InitialState = successorSettings.physicalInitialState(:) - target.x(:);
    end
    % Both exact P2h and feasible P2hf evaluate lower-value witnesses through
    % bmpc_witness_rollout_mex; P2hf also uses bmpc_explicit_first_hit_mex.
    % Build missing native kernels at controller preparation, never in feedback.
    build_bmpc_hf_mex();
    if isExact && exist('fmincon', 'file') ~= 2
        error('BMPC:FminconRequired', 'Exact successor-value QCQP requires fmincon.');
    end
end

function sc = bmpc_controller_deviation_core(core, target)
    % Shift to deviation coordinates: x = xs + e, U = Ueq + v, W = Ueq + w.
    % The fixed-target lower tracking objective has zero linear term in (e,w):
    %   J_L(w;e)=0.5*w'*H_L*w + (C_x*e)'*w + 0.5*e'*Y_Lmod*e.
    assert(strcmp(core.coordinateFrame, 'physical'), 'BMPC:Coordinates', ...
        'Only a physical canonical core may be translated.');
    N = core.dimensions.N;
    NU = core.dimensions.nU;
    nx = core.dimensions.n;
    nu = core.dimensions.m;
    xs = target.x(:);
    us = target.u(:);
    Ueq = kron(ones(N, 1), us);
    sc = core;
    sc.coordinateFrame = 'deviation';
    for key = {'lower', 'upper'}
        name = key{1};
        c = core.(name);
        c.b0 = c.b0 + c.Bx * xs - c.A * Ueq;
        % The physical problem includes affine inequalities only.
        if strcmp(name, 'lower')
            % The equilibrium reference is zero in deviation coordinates.
            c.f0 = zeros(NU, 1);
        else
            c.constant = bmpc_upper_objective(c, xs, Ueq);
            c.stateLinear = c.Y * xs + c.Cx.' * Ueq + c.stateLinear;
            c.f0 = c.H * Ueq + c.Cx * xs + c.f0;
            c.linearAtX = c.stateLinear;
        end
        sc.(name) = c;
    end
    sc.inputBounds.min = core.inputBounds.min - us;
    sc.inputBounds.max = core.inputBounds.max - us;
    sc.terminal.hf = core.terminal.hf - core.terminal.Hf * xs;
    sc.steady.x = zeros(nx, 1);
    sc.steady.u = zeros(nu, 1);
    sc.steady.theta = zeros(nu, 1);
end

function view = bmpc_controller_nominal_view(core, T, D, formulation)
    %BMPC_CONTROLLER_NOMINAL_VIEW Affine QP for P2^M: U=D*x+T*z.
    upperCost = core.upper;
    G = [core.lower.A; core.upper.A];
    b0 = [core.lower.b0; core.upper.b0];
    Bx = [core.lower.Bx; core.upper.Bx];
    H_U = upperCost.H;
    C_U = upperCost.Cx;
    c_U = upperCost.f0;
    H_M = T.' * H_U * T;
    G_M = G * T;
    F_M = T.' * (H_U * D + C_U);
    f_M0 = T.' * c_U;
    b_M0 = b0;
    B_M = Bx - G * D;
    % U = D*x + T*z; f(z;x) and G(z;x) are affine in x.
    affine = struct('f0', f_M0, 'Fx', F_M, 'b0', b_M0, 'Bx', B_M);
    view = bmpc_reduced_qp_model(formulation, H_M, G_M, T, D, affine);
    view.coordinateFrame = core.coordinateFrame;
    view.decisionCoordinates = 'unspecified';
end

function M = bmpc_controller_reference_orth(a)
    % Return an orthonormal basis of the span, using a fixed SVD tolerance.
    cn = sqrt(sum(a .^ 2, 1));
    a = bsxfun(@rdivide, a(:, cn > 1e-14), cn(cn > 1e-14));
    [u, s, ~] = svd(a, 'econ');
    v = diag(s);
    if isempty(v)
        M = zeros(size(a, 1), 0);
    else
        M = u(:, v > 1e-10 * v(1));
    end
end

function out = bmpc_controller_constraint_rows(pred, spec, qp)
    %BMPC_CONTROLLER_CONSTRAINT_ROWS Physical finite-horizon inequality condensing.
    % X=[x1;...;xN]=Abar*x0+Bbar*U; U is the physical plant input.
    % spec.bounds: xMin/xMax (state x1..xN), uMin/uMax (u0..uN-1).
    % spec.stage: Cx*x_(k+1)+Cu*u_k <= c, with optional stages and stateTime.
    % spec.terminal: A*x_N+Cu*u_(N-1) <= b.
    % spec.condensed: AU*U <= b0+Bx*x0.
    % Only affine inequalities are admitted; rowGroups identifies their origin.
    n = pred.n;
    m = pred.m;
    N = pred.N;
    NU = N * m;
    Abar = pred.Abar;
    Bbar = pred.Bbar;
    Iu = eye(NU);
    zeroState = zeros(NU, n);
    G = zeros(0, NU);
    b0 = zeros(0, 1);
    Bx = zeros(0, n);
    rowGroups = struct();

    if isfield(spec, 'bounds') && ~isempty(spec.bounds)
        b = spec.bounds;
        [uMin, uMax] = bmpc_cc_bounds(b, 'u', m, N);
        [xMin, xMax] = bmpc_cc_bounds(b, 'x', n, N);
        % Direct input bounds and predicted-state bounds use the same U coordinates.
        append_bound('inputUpper', uMax, Iu, zeroState, 1);
        append_bound('inputLower', uMin, Iu, zeroState, -1);
        append_bound('stateUpper', xMax, Bbar, Abar, 1);
        append_bound('stateLower', xMin, Bbar, Abar, -1);
    end
    if isfield(spec, 'stage') && ~isempty(spec.stage)
        st = spec.stage;
        for t = 1:numel(st)
            b = st(t);
            steps = bmpc_optional_field(b, 'steps', 1:N);
            steps = steps(:).';
            stateTime = char(bmpc_optional_field(b, 'stateTime', 'next'));
            [Ci, Cv, ci] = bmpc_cc_group_rows(b, 'Cx', 'Cu', 'c', n, m);
            for k = steps
                [Ak, Bk] = state_map(k, stateTime);
                ik = (k - 1) * m + (1:m);
                [Gk, h, J] = mix(Ci, Cv, ci, Ak, Bk, Iu(ik, :), zeroState(ik, :));
                append_ineq(Gk, h, J, sprintf('stage%d_%d', t, k));
            end
        end
    end
    if isfield(spec, 'terminal') && ~isempty(spec.terminal)
        b = spec.terminal;
        [Ci, Cv, ci] = bmpc_cc_group_rows(b, 'A', 'Cu', 'b', n, m);
        [Ak, Bk] = state_map(N, 'next');
        ik = (N - 1) * m + (1:m);
        [Gk, h, J] = mix(Ci, Cv, ci, Ak, Bk, Iu(ik, :), zeroState(ik, :));
        append_ineq(Gk, h, J, 'terminal');
    end
    if isfield(spec, 'condensed') && ~isempty(spec.condensed)
        b = spec.condensed;
        Gk = bmpc_cc_block(b, 'AU', NU);
        h = bmpc_cc_rhs(b, 'b0', size(Gk, 1));
        J = param(b, 'Bx', size(Gk, 1));
        append_ineq(Gk, h, J, 'condensed');
    end
    out = qp;
    out.A = G;
    out.b0 = b0;
    out.Bx = Bx;
    out.rowGroups = rowGroups;

    function [Ak, Bk] = state_map(k, which)
        if strcmp(which, 'pre') && k == 1
            Ak = eye(n);
            Bk = zeros(n, NU);
        else
            j = k;
            if strcmp(which, 'pre')
                j = k - 1;
            end
            ix = (j - 1) * n + (1:n);
            Ak = Abar(ix, :);
            Bk = Bbar(ix, :);
        end
    end

    function append_bound(name, vec, T, D, sgn)
        start = size(G, 1);
        if ~isempty(vec)
            for k = 1:N
                ki = (k - 1) * size(T, 1) / N + (1:size(T, 1) / N);
                v = vec((k - 1) * numel(vec) / N + (1:numel(vec) / N));
                used = isfinite(v);
                if any(used)
                    I = eye(numel(v));
                    I = I(used, :);
                    append_ineq(sgn * I * T(ki, :), sgn * v(used), -sgn * I * D(ki, :), '');
                end
            end
        end
        rowGroups.(name) = start + (1:(size(G, 1) - start));
    end

    function [rowG, h, J] = mix(Ci, Cv, ci, Ak, Bk, Ti, Di)
        rowG = Ci * Bk + Cv * Ti;
        h = ci;
        J = -(Ci * Ak + Cv * Di);
    end

    function append_ineq(blockG, h, J, name)
        old = size(G, 1);
        G = [G; blockG];
        b0 = [b0; h];
        Bx = [Bx; J];
        if ~isempty(name)
            rowGroups.(name) = old + (1:size(blockG, 1));
        end
    end

    function J = param(b, key, rows)
        J = bmpc_optional_field(b, key, zeros(rows, n));
        J = double(J);
    end
end

function [lo, hi] = bmpc_cc_bounds(b, prefix, m, N)
    lo = bmpc_cc_expand_bound(bmpc_optional_field(b, [prefix 'Min'], []), m, N);
    hi = bmpc_cc_expand_bound(bmpc_optional_field(b, [prefix 'Max'], []), m, N);
end

function v = bmpc_cc_expand_bound(v, m, N)
    if isempty(v)
        return;
    end
    v = double(v(:));
    if numel(v) == m
        v = repmat(v, N, 1);
    end
end

function [Ci, Cv, ci] = bmpc_cc_group_rows(s, xkey, ukey, bkey, n, m)
    Ci = bmpc_optional_field(s, xkey, zeros(0, n));
    Cv = bmpc_optional_field(s, ukey, []);
    if isempty(Ci)
        if isempty(Cv)
            Ci = zeros(0, n);
        else
            Ci = zeros(size(Cv, 1), n);
        end
    end
    if isempty(Cv)
        Cv = zeros(size(Ci, 1), m);
    end
    ci = bmpc_cc_rhs(s, bkey, size(Ci, 1));
end

function G = bmpc_cc_block(s, name, q)
    G = bmpc_optional_field(s, name, zeros(0, q));
    G = double(G);
end

function h = bmpc_cc_rhs(s, name, rows)
    h = bmpc_optional_field(s, name, zeros(rows, 1));
    h = double(h(:));
end

function v = bmpc_optional_field(s, name, fallback)
    % Return a specified nonempty field, or its default value.
    if isfield(s, name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = fallback;
    end
end

function v = bmpc_controller_cost_vector(s, name, fallback)
    v = bmpc_optional_field(s, name, fallback);
    v = double(v(:));
end

%% Local utilities -- options, values, and affine-QP evaluation.
function value = lqr_value(x, xs, W)
    e = x(:) - xs(:);
    value = e.' * W * e;
end

function model = bmpc_fixed_reference_lower_model(valueCore, options, lowerQPService)
    % Fixed-reference lower QP in deviation coordinates, used to evaluate V_L.
    NU = valueCore.dimensions.nU;
    lowerService = BmpcService_QP_OriginalLower(valueCore, options, lowerQPService.cache);
    model = struct('core', valueCore, 'options', options, 'q', NU, ...
        'lowerService', lowerService);
    % Retain the factorized lower Hessian for repeated value evaluations.
end

function view = bmpc_reduced_qp_model(formulation, H, A, T, D, coeff)
    %BMPC_REDUCED_QP_MODEL Common nominal parametric upper-QP data.
    %   view = bmpc_reduced_qp_model(formulation,H,A,T,D,affineCoefficients)
    %
    % Condensed reference-space QP:
    %   U = D*x + T*z
    %   min_z 0.5*z'*H*z + (f0 + Fx*x)'*z
    %   s.t.  A*z <= b0 + Bx*x.
    %
    % Coefficients are fixed at controller preparation.  For any state x,
    % f(x)=Fx*x+f0, b(x)=b0+Bx*x, and U(x,z)=D*x+T*z.
    H = 0.5 * (H + H');
    nx = size(D, 2);
    f0 = coeff.f0(:);
    Fx = coeff.Fx;
    b0 = coeff.b0(:);
    Bx = coeff.Bx;
    affine = struct('H', H, 'A', A, 'T', T, 'D', D, 'f0', f0, 'Fx', Fx, 'b0', b0, 'Bx', Bx);
    view = struct('formulation', char(formulation), 'H', H, 'A', A, 'T', T, 'D', D, 'affine', affine, ...
        'stateDimension', nx, 'inputDimension', size(T, 1), 'decisionDimension', size(T, 2));
end
