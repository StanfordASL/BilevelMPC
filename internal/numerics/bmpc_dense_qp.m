function a = bmpc_dense_qp(c, f, b, o)
    % Solve one prepared inequality QP; only f, b and acceptance tolerances vary.
    % Whitening changes coordinates without perturbing the objective.
    % Accept only if the original primal and KKT residuals meet tolerances.
    if nargin < 4 || isempty(o)
        o = bmpc_solver_options();
    end

    %% A. Original QP: min_z 0.5*z'*H*z + f'*z, subject to A*z <= b.
    % A, H are prepared offline; f and b may change with each feedback state.
    H = c.H;
    A = c.A;
    f = f(:);
    b = b(:);
    % A zero-dimensional decision vector is checked without invoking quadprog.
    if size(H, 1) == 0
        primal = max([0; -b]);
        accepted = all(isfinite(b)) && primal <= o.LinearTolerance;
        a = struct('z', zeros(0, 1), 'mu', zeros(size(b)), ...
            'exitflag', 2 * double(accepted) - 1, 'output', struct('iterations', 0), ...
            'solver_ms', NaN, 'numericCall', false, 'primal', primal, ...
            'dual', 0, 'stationarity', 0, 'complementarity', 0, ...
            'accepted', accepted);
        a = bmpc_dense_qp_result_fields(a);
        return;
    end

    %% B. Prepared coordinates and the unconstrained KKT shortcut.
    V = c.V;
    Ht = c.Ht;
    At = c.At;
    sc = c.scale;
    bt = b ./ sc;
    R = c.cholH;
    pd = ~c.isPD;
    opt = c.options;
    numeric = false;
    output = struct;
    flag = NaN;
    mu = zeros(size(b));
    if pd == 0
        z = -(R \ (R' \ f));
        [unconstrainedOK, ~, ~] = bmpc_qp_unconstrained_check( ...
            H, f, A, b, z, 1e-12, o.KKTTolerance);
        if ~unconstrainedOK
            pd = 1;
        end
    end

    %% C. Constrained numerical solve: quadprog in whitened coordinates.
    % External quadprog() is used only when the original analytic point fails.
    if pd ~= 0
        numeric = true;
        try
            [zt, ~, flag, output, lambda] = quadprog(Ht, V' * f, At, bt, [], [], [], [], zeros(size(f)), opt);
            if isempty(zt)
                z = nan(size(f));
            else
                z = V * zt;
            end
            if ~isempty(lambda) && isfield(lambda, 'ineqlin')
                mu = max(lambda.ineqlin, 0) ./ sc;
            end
        catch err
            z = nan(size(f));
            flag = -1;
            output = struct('message', err.message);
        end
    else
        flag = 1;
        output.iterations = 0;
    end

    %% D. Original-coordinate primal and KKT acceptance.
    % Never use the whitened solver exit flag alone as physical certification.
    a = struct('z', z, 'mu', mu, 'exitflag', flag, 'output', output, ...
        'solver_ms', NaN, 'numericCall', numeric);
    a = bmpc_qp_original_acceptance(a, H, f, A, b, o);
    a = bmpc_dense_qp_result_fields(a);
end

function a = bmpc_qp_original_acceptance(a, H, f, A, b, o)
    % Report primal, dual, stationarity, and complementarity residuals.
    z = a.z;
    mu = a.mu;
    slack = b - A * z;
    grad = H * z + f + A.' * mu;
    a.primal = max([0; -slack]);
    a.dual = max([0; -mu]);
    a.stationarity = norm(grad, inf) / max([1, norm(H * z, inf), norm(f, inf), norm(A.' * mu, inf)]);
    a.complementarity = norm(mu .* slack, inf) / max(1, norm(mu, inf) * norm(slack, inf));
    a.accepted = a.exitflag > 0 && all(isfinite([z; mu])) && a.primal <= o.LinearTolerance && ...
        a.dual <= o.KKTTolerance && a.stationarity <= o.KKTTolerance && ...
        a.complementarity <= o.KKTTolerance;
end

function a = bmpc_dense_qp_result_fields(a)
    % Return the accepted input and numerical solver evidence.
    a.lambda = struct('ineqlin', a.mu);
    a.maxViolation = a.primal;
    if ~a.numericCall
        a.solver = 'analytic-unconstrained';
    else
        a.solver = 'quadprog-inequality';
    end
end
