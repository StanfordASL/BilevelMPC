function [x, info] = bmpc_direct_qcqp_sqp(model, spec)
    %BMPC_DIRECT_QCQP_SQP Solve a convex QCQP by SQP with KKT verification.
    % model: H,q,A,b,Aeq,beq,C,c,radiusSquared,x0, with
    %   min .5*x'*H*x+q'*x
    %   A*x<=b, Aeq*x=beq, ||C*x+c||^2<=radiusSquared.
    % A zero radius is the equality C*x=-c; positive radii define ellipsoids.
    % Numerical KKT checks use these decision coordinates.
    %
    % spec: ConstraintTolerance, OptimalityTolerance, StepTolerance,
    %       MaxIterations, MaxFunctionEvaluations, Display, KKTTolerance.
    % KKTTolerance bounds primal, dual, stationarity, and complementarity
    % residuals in the supplied numerical coordinates.

    %% A. Screen one convex joint QCQP in numerical decision coordinates.
    model = screen_model(model);
    spec = screen_spec(spec);
    n = numel(model.q);
    x = nan(n, 1);
    info = struct('called', false, 'accepted', false, 'optimal', false, ...
        'exitflag', NaN, 'output', struct(), 'lambda', [], ...
        'solver', 'fmincon-sqp-qcqp', 'objectiveRepresentation', 'direct-quadratic', ...
        'linearRepresentation', 'native-linear', 'model', model, 'options', spec, ...
        'rawPoint', [], 'rawObjective', NaN, 'rawGradient', [], ...
        'solverFirstOrderReturn', false, 'solverSmallStepReturn', false, ...
        'eligibleTermination', false, 'quadraticAsEquality', model.radiusSquared == 0, ...
        'status', 'SQP_not_called', 'rejectionReason', '', 'iterations', NaN, ...
        'singleton', false, 'singletonCertificate', [], ...
        'kkt', empty_kkt(), 'error', error_record(), 'elapsed_ms', NaN, ...
        'attempts', repmat(empty_attempt(), 0, 1));

    %% B. Constraint representation: ||C*x + c||^2 <= rho.
    % At rho = 0, convert this constraint to the exact equality C*x = -c.
    Aeq = model.Aeq;
    beq = model.beq;
    hasQuadratic = size(model.C, 1) > 0;
    activeQuadratic = hasQuadratic && model.radiusSquared > 0;
    info.quadraticAsEquality = hasQuadratic && model.radiusSquared == 0;
    if hasQuadratic && model.radiusSquared == 0
        Aeq = [Aeq; model.C];
        beq = [beq; -model.c];
    end
    if activeQuadratic
        nonlinear = @quadratic_constraint;
    else
        nonlinear = [];
    end
    info.suppliedEqualityA = Aeq;
    info.suppliedEqualityB = beq;
    info.suppliedQuadratic = activeQuadratic;
    clock = tic;

    %% C. Zero-dimensional feasibility certificate without an SQP call.
    if n == 0
        x = zeros(0, 1);
        certificate = singleton_certificate(model, Aeq, beq, spec);
        info.singleton = true;
        info.singletonCertificate = certificate;
        info.kkt.Source = 'not-called-singleton';
        info.accepted = certificate.Passed;
        info.optimal = info.accepted;
        if info.accepted
            info.status = 'SQP_singleton_certified';
        else
            info.status = 'SQP_singleton_infeasible';
            info.rejectionReason = 'constant-constraint-violation';
        end
        info.elapsed_ms = 1000 * toc(clock);
        return;
    end

    %% D. External fmincon SQP, followed by independent KKT acceptance.
    % fmincon termination status does not by itself certify a QCQP solution.
    attempt = empty_attempt();
    attempt.model = model;
    attempt.options = spec;
    attempt.suppliedEqualityA = Aeq;
    attempt.suppliedEqualityB = beq;
    attempt.suppliedQuadratic = activeQuadratic;
    try
        options = optimoptions('fmincon', 'Algorithm', 'sqp', ...
            'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true, ...
            'ConstraintTolerance', spec.ConstraintTolerance, ...
            'OptimalityTolerance', spec.OptimalityTolerance, ...
            'StepTolerance', spec.StepTolerance, ...
            'MaxIterations', spec.MaxIterations, ...
            'MaxFunctionEvaluations', spec.MaxFunctionEvaluations, ...
            'Display', spec.Display, 'ScaleProblem', false);
        info.called = true;
        attempt.called = true;
        [returned, objective, flag, output, lambda, gradient] = fmincon( ...
            @quadratic_objective, model.x0, model.A, model.b, Aeq, beq, ...
            [], [], nonlinear, options);

        % Retain solver status and multipliers for numerical verification.
        info.exitflag = flag;
        info.output = output;
        info.lambda = lambda;
        info.rawPoint = returned;
        info.rawObjective = objective;
        info.rawGradient = gradient;
        attempt.rawPoint = returned;
        attempt.rawObjective = objective;
        attempt.rawGradient = gradient;
        attempt.exitflag = flag;
        attempt.output = output;
        attempt.lambda = lambda;
        if isstruct(output) && isscalar(output) && isfield(output, 'iterations')
            info.iterations = output.iterations;
        end
        validFlag = isnumeric(flag) && isreal(flag) && isscalar(flag) && isfinite(flag);
        info.solverFirstOrderReturn = validFlag && flag == 1;
        info.solverSmallStepReturn = validFlag && flag == 2;
        info.eligibleTermination = info.solverFirstOrderReturn || info.solverSmallStepReturn;
        validPoint = isnumeric(returned) && isreal(returned) && numel(returned) == n && ...
            all(isfinite(returned(:)));
        if validPoint
            x = reshape(returned, n, 1);
            info.kkt = returned_kkt(x, model, Aeq, beq, lambda, spec);
        end

        if ~info.eligibleTermination
            info.status = 'SQP_solver_failed';
            info.rejectionReason = 'ineligible-exitflag';
        elseif ~validPoint
            info.status = 'SQP_invalid_candidate';
            info.rejectionReason = 'nonfinite-or-missized-point';
        elseif ~info.kkt.Available
            info.status = 'SQP_kkt_unavailable';
            info.rejectionReason = info.kkt.UnavailableReason;
        elseif ~info.kkt.PrimalPassed
            info.status = 'SQP_primal_check_failed';
            info.rejectionReason = 'native-primal-residual';
        elseif ~info.kkt.Passed
            info.status = 'SQP_kkt_failed';
            info.rejectionReason = 'native-kkt-residual';
        else
            info.accepted = true;
            info.optimal = true;
            info.status = 'SQP_certified';
        end
    catch err
        info.error = error_record(err);
        attempt.error = info.error;
        info.status = 'SQP_exception';
        info.rejectionReason = err.identifier;
    end
    info.elapsed_ms = 1000 * toc(clock);
    if info.called
        attempt.elapsed_ms = info.elapsed_ms;
        attempt.kkt = info.kkt;
        attempt.accepted = info.accepted;
        attempt.status = info.status;
        attempt.rejectionReason = info.rejectionReason;
        info.attempts = attempt;
    end

    function [value, gradient] = quadratic_objective(v)
        gradient = model.H * v + model.q;
        value = .5 * v' * (model.H * v) + model.q' * v;
    end

    function [inequality, equality, G, Geq] = quadratic_constraint(v)
        residual = model.C * v + model.c;
        inequality = residual' * residual - model.radiusSquared;
        equality = zeros(0, 1);
        G = 2 * model.C' * residual;
        Geq = zeros(n, 0);
    end
end

function model = screen_model(model)
    assert(isstruct(model) && isscalar(model), 'BMPC:SQPModel', 'Expected one direct-QCQP model.');
    fields = {'H', 'q', 'A', 'b', 'Aeq', 'beq', 'C', 'c', 'radiusSquared', 'x0'};
    assert(all(isfield(model, fields)), 'BMPC:SQPModel', 'Direct-QCQP model fields are incomplete.');
    for j = 1:numel(fields)
        name = fields{j};
        value = model.(name);
        assert(isnumeric(value) && isreal(value) && all(isfinite(value(:))), ...
            'BMPC:SQPModel', 'Nonfinite/nonreal coefficient: %s.', name);
        model.(name) = full(double(value));
    end
    n = numel(model.q);
    assert(isequal(size(model.H), [n, n]) && numel(model.x0) == n, ...
        'BMPC:SQPModel', 'Invalid objective or initial-point dimensions.');
    model.q = reshape(model.q, n, 1);
    model.x0 = reshape(model.x0, n, 1);
    model.b = model.b(:);
    model.beq = model.beq(:);
    model.c = model.c(:);
    assert(isequal(size(model.A), [numel(model.b), n]) && ...
        isequal(size(model.Aeq), [numel(model.beq), n]) && ...
        isequal(size(model.C), [numel(model.c), n]), ...
        'BMPC:SQPModel', 'Invalid constraint dimensions.');
    assert(isscalar(model.radiusSquared) && model.radiusSquared >= 0, ...
        'BMPC:SQPModel', 'Squared radius must be finite and nonnegative.');
    if n > 0
        assert(norm(model.H - model.H', inf) <= 256 * eps(max(1, norm(model.H, inf))) * n, ...
            'BMPC:SQPModel', 'Objective Hessian is not symmetric.');
        % Symmetrization preserves the supplied quadratic form. This symmetric
        % matrix is the coefficient retained in info.model and attempts.model.
        model.H = .5 * (model.H + model.H');
        % Preserve the original quadratic objective curvature.
        assert(min(eig(model.H)) >= -256 * eps(max(1, norm(model.H, 2))) * n, ...
            'BMPC:SQPModel', 'The supplied objective is not numerically convex.');
    end
end

function spec = screen_spec(spec)
    fields = {'ConstraintTolerance', 'OptimalityTolerance', 'StepTolerance', ...
        'MaxIterations', 'MaxFunctionEvaluations', 'Display', 'KKTTolerance'};
    assert(isstruct(spec) && isscalar(spec) && all(isfield(spec, fields)), ...
        'BMPC:SQPOptions', 'Expected screened SQP/certificate options.');
    assert(isempty(setdiff(fieldnames(spec), fields)), ...
        'BMPC:SQPOptions', 'Unknown direct-SQP option.');
    for j = [1:5, 7]
        name = fields{j};
        value = spec.(name);
        assert(isnumeric(value) && isreal(value) && isscalar(value) && isfinite(value) && value > 0, ...
            'BMPC:SQPOptions', 'Invalid %s.', name);
        spec.(name) = double(value);
    end
    assert(spec.MaxIterations == fix(spec.MaxIterations) && ...
        spec.MaxFunctionEvaluations == fix(spec.MaxFunctionEvaluations), ...
        'BMPC:SQPOptions', 'Iteration/evaluation limits must be positive integers.');
    assert((ischar(spec.Display) && isrow(spec.Display)) || ...
        (isstring(spec.Display) && isscalar(spec.Display)), ...
        'BMPC:SQPOptions', 'Display must be a text scalar.');
    spec.Display = char(spec.Display);
    assert(any(strcmp(spec.Display, {'none', 'off', 'iter', 'iter-detailed', 'final', ...
        'final-detailed', 'notify', 'notify-detailed'})), ...
        'BMPC:SQPOptions', 'Unsupported Display value.');
end

function check = returned_kkt(x, m, Aeq, beq, lambda, spec)
    check = empty_kkt();
    n = numel(x);
    if ~isstruct(lambda) || ~isscalar(lambda)
        check.UnavailableReason = 'missing-returned-multiplier-structure';
        return;
    end
    activeQuadratic = size(m.C, 1) > 0 && m.radiusSquared > 0;
    [linear, ok1] = multiplier(lambda, 'ineqlin', size(m.A, 1));
    [equality, ok2] = multiplier(lambda, 'eqlin', size(Aeq, 1));
    [quadratic, ok3] = multiplier(lambda, 'ineqnonlin', double(activeQuadratic));
    [~, ok4] = multiplier(lambda, 'eqnonlin', 0);
    ok5 = unused_bound_multiplier(lambda, 'lower', n) && ...
        unused_bound_multiplier(lambda, 'upper', n);
    if ~(ok1 && ok2 && ok3 && ok4 && ok5)
        check.UnavailableReason = 'nonfinite-missized-or-unused-multipliers';
        return;
    end
    gradient = m.H * x + m.q;
    linearResidual = m.A * x - m.b;
    equalityResidual = Aeq * x - beq;
    lagrangian = gradient + m.A' * linear + Aeq' * equality;
    qresidual = m.C * x + m.c;
    originalQuadratic = qresidual' * qresidual - m.radiusSquared;
    complementarity = linear .* linearResidual;
    if activeQuadratic
        lagrangian = lagrangian + 2 * quadratic * (m.C' * qresidual);
        complementarity = [complementarity; quadratic * originalQuadratic];
    end
    if ~all(isfinite([gradient; lagrangian; linearResidual; equalityResidual; ...
        originalQuadratic; complementarity]))
        check.UnavailableReason = 'nonfinite-native-residual';
        return;
    end
    check.Available = true;
    check.UnavailableReason = '';
    check.StationarityAbs = max([0; abs(lagrangian)]);
    check.ComplementarityAbs = max([0; abs(complementarity)]);
    check.DualViolation = max([0; -linear; -quadratic]);
    check.LinearViolation = max([0; linearResidual]);
    check.EqualityViolation = max([0; abs(equalityResidual)]);
    check.QuadraticResidual = originalQuadratic;
    check.QuadraticViolation = max(0, originalQuadratic);
    check.PrimalViolation = max([check.LinearViolation, check.EqualityViolation, check.QuadraticViolation]);
    check.PrimalPassed = check.PrimalViolation <= spec.ConstraintTolerance;
    check.StationarityPassed = check.StationarityAbs <= spec.KKTTolerance;
    check.ComplementarityPassed = check.ComplementarityAbs <= spec.KKTTolerance;
    check.DualPassed = check.DualViolation <= spec.KKTTolerance;
    check.Passed = check.PrimalPassed && check.StationarityPassed && ...
        check.ComplementarityPassed && check.DualPassed;
    check.ConstraintTolerance = spec.ConstraintTolerance;
    check.KKTTolerance = spec.KKTTolerance;
    check.Gradient = gradient;
    check.LagrangianGradient = reshape(lagrangian, n, 1);
end

function certificate = singleton_certificate(m, Aeq, beq, spec)
    x = zeros(0, 1);
    linear = m.A * x - m.b;
    equality = Aeq * x - beq;
    residual = m.C * x + m.c;
    quadratic = residual' * residual - m.radiusSquared;
    certificate = struct('Source', 'unique-point-after-affine-elimination', ...
        'LinearViolation', max([0; linear]), ...
        'EqualityViolation', max([0; abs(equality)]), ...
        'QuadraticResidual', quadratic, 'QuadraticViolation', max(0, quadratic), ...
        'ConstraintTolerance', spec.ConstraintTolerance, 'PrimalViolation', NaN, 'Passed', false);
    certificate.PrimalViolation = max([certificate.LinearViolation, ...
    certificate.EqualityViolation, certificate.QuadraticViolation]);
    certificate.Passed = isfinite(certificate.PrimalViolation) && ...
        certificate.PrimalViolation <= spec.ConstraintTolerance;
end

function [value, ok] = multiplier(lambda, name, count)
    value = zeros(0, 1);
    ok = count == 0;
    if ~isfield(lambda, name)
        return;
    end
    raw = lambda.(name);
    ok = isnumeric(raw) && isreal(raw) && numel(raw) == count && all(isfinite(raw(:)));
    if ok
        value = reshape(raw, count, 1);
    end
end

function ok = unused_bound_multiplier(lambda, name, n)
    % Accept empty or zero bound multipliers when no bound is present.
    if ~isfield(lambda, name)
        ok = true;
        return;
    end
    value = lambda.(name);
    ok = isnumeric(value) && isreal(value) && ...
        (isempty(value) || numel(value) == n) && all(isfinite(value(:))) && all(value(:) == 0);
end

function check = empty_kkt()
    check = struct('Available', false, 'Passed', false, 'Source', 'returned-native-multipliers', ...
        'Normalization', 'absolute-in-supplied-sqp-coordinates', ...
        'UnavailableReason', 'candidate-or-multipliers-unavailable', ...
        'StationarityAbs', Inf, 'ComplementarityAbs', Inf, 'DualViolation', Inf, ...
        'LinearViolation', Inf, 'EqualityViolation', Inf, 'QuadraticResidual', NaN, ...
        'QuadraticViolation', Inf, 'PrimalViolation', Inf, ...
        'PrimalPassed', false, 'StationarityPassed', false, 'ComplementarityPassed', false, ...
        'DualPassed', false, 'ConstraintTolerance', NaN, 'KKTTolerance', NaN, ...
        'Gradient', [], 'LagrangianGradient', []);
end

function attempt = empty_attempt()
    attempt = struct('called', false, 'model', [], 'options', [], ...
        'suppliedEqualityA', [], 'suppliedEqualityB', [], 'suppliedQuadratic', false, ...
        'rawPoint', [], 'rawObjective', NaN, 'rawGradient', [], ...
        'exitflag', NaN, 'output', struct(), 'lambda', [], ...
        'accepted', false, 'status', 'SQP_not_called', 'rejectionReason', '', ...
        'kkt', empty_kkt(), 'error', error_record(), 'elapsed_ms', NaN);
end

function record = error_record(err)
    record = struct('Identifier', '', 'Message', '', 'Stack', []);
    if nargin > 0
        record.Identifier = err.identifier;
        record.Message = err.message;
        record.Stack = err.stack;
    end
end
