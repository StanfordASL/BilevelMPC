function cfg = QuadrotorConfig()
    %QUADROTORCONFIG Linearized 12-state, four-input quadrotor MPC.
    %   cfg = QuadrotorConfig(); law = BilevelMPC(cfg,'P2');
    %   Includes physical dynamics, lower tracking MPC, and upper objective.
    cfg = struct();

    %% A. Physical plant and prediction horizon
    % Discrete-time hover model adapted from the OSQP MPC example.
    % See docs/MODEL_PROVENANCE_OSQP.md for source and license attribution.
    A = eye(12);
    A(1:3, 7:9) = .1 * eye(3);
    A(4, [1 7 10]) = [.0488 .0016 .0992];
    A(5, [2 8 11]) = [-.0488 -.0016 .0992];
    A(6, 12) = .0992;
    A(10, [1 7 10]) = [.9734 .0488 .9846];
    A(11, [2 8 11]) = [-.9734 -.0488 .9846];
    A(12, 12) = .9846;
    B = [ 0 -.0726   0        .0726; ...
        -.0726   0       .0726    0; ...
        -.0152   .0152 -.0152    .0152; ...
        0 -.0006   0        .0006; ...
        .0006   0 -.0006    0; ...
        .0106   .0106   .0106    .0106; ...
        0 -1.4512   0       1.4512; ...
        -1.4512   0       1.4512   0; ...
        -.3049   .3049 -.3049    .3049; ...
        0 -.0236   0        .0236; ...
        .0236   0 -.0236    0; ...
        .2107   .2107   .2107    .2107];
    cfg.model = struct('A', A, 'B', B);
    cfg.N = 20; % Paper prediction horizon; condensed matrices are built from A/B.
    cfg.SampleTime = 0.1; % Physical sample period (s), consistent with the fixed discrete-time A/B.

    %% B. Lower tracking MPC: J_L and terminal conditions
    % Stage cost: 0.5*x'*Q_L*x + 0.5*u'*R_L*u.
    QL = diag([8 8 2 2.5 2.5 3 0.7 0.7 0.2 1 1 1]);
    QL(4, 7) = 0.5;
    QL(7, 4) = 0.5;
    QL(5, 8) = -0.5;
    QL(8, 5) = -0.5;
    RL = 0.5 * eye(4);
    cfg.lower.cost = struct('Q', QL, 'R', RL, 'Q0', QL);
    % Q0=QL includes the initial-state quadratic term in the lower value.
    cfg.lower.terminalDesign = struct('method', 'dare-invariant-polytope');

    % Lower stage inequalities A_L*x_{k+1} <= b_L, k=0,...,N-1.
    % x = [Euler angles (1:3); positions (4:6); angular rates (7:9);
    %      translational velocities (10:12)].
    I = eye(12);
    controlledRows = [1 2 3 7 8 9 10 11 12];
    stageLimits = [20 * pi / 180 20 * pi / 180 60 * pi / 180 1.25 1.25 1.25 2 2 2].';
    AL = [I(controlledRows, :); -I(controlledRows, :)];
    bL = [stageLimits; stageLimits];
    cfg.lower.constraints.stage = struct('Cx', AL, 'c', bL, ...
        'stateTime', 'next');

    % Lower physical-input boxes uMin <= u_k <= uMax.
    cfg.lower.constraints.bounds = struct('uMin', -ones(4, 1), ...
        'uMax', 0.8 * ones(4, 1));

    % Terminal design starts from A_T*x<=b_T and constructs an invariant set.
    % Its cost P_L is the stabilizing DARE solution.
    AT = [I(4:6, :); -I(4:6, :)];
    bT = 0.12 * ones(6, 1);
    cfg.lower.constraints.terminalSeed = struct('A', AT, 'b', bT);

    %% C. Upper economic objective J_U and physical constraints
    QU = diag([0.02 0.02 0.2 1 1 1 0.01 0.01 0.02 0.05 0.05 0.1]);
    RU = 1e4 * eye(4);
    PU = zeros(12);
    cfg.upper.cost = struct('Q', QU, 'R', RU, 'P', PU, 'Q0', QU);

    % Upper workspace constraints: p_x<=0.05 m, p_z<=0.05 m at each step.
    AU = I([4 6], :);
    bU = [0.05; 0.05];
    cfg.upper.constraints.stage = struct('Cx', AU, 'c', bU, ...
        'stateTime', 'next');

    % To change the workspace, set stage.Cx and stage.c to the desired rows.

    %% D. Equilibrium manifold: [x_inf;u_inf] = [Zx;Zu]*theta_inf
    % An empty basis selects the kernel basis of [I-A,-B].
    cfg.steadyState = struct('basis', []); % optional user-supplied [Zx;Zu]

end
