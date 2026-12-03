function cfg = ToyConfig()
    %TOYCONFIG Double-integrator MPC with lower tracking and upper objectives.
    %   cfg = ToyConfig(); law = BilevelMPC(cfg,'P2');
    %   Solver options and stabilization parameters are selected when creating law.
    cfg = struct();

    %% A. Physical plant and prediction horizon
    cfg.SampleTime = 0.25;
    % x=[position;velocity], u=acceleration; steady pairs span ker([I-A,-B]).
    A = [1 cfg.SampleTime; 0 1];
    B = [.5 * cfg.SampleTime ^ 2; cfg.SampleTime];
    cfg.model = struct('A', A, 'B', B);
    cfg.N = 10;

    %% B. Lower tracking MPC: J_L and terminal conditions
    % Tracking stage cost: 0.5*||x-x_ref||_Q^2+0.5*||u-u_ref||_R^2.
    cfg.lower.cost = struct('Q', eye(2), 'R', 1);
    % Terminal cost is obtained by DARE; terminal velocity satisfies |v_N|<=0.1.
    cfg.lower.terminalDesign = struct('method', 'dare-given-polytope');
    % Lower input bounds: |u_k|<=0.5.
    cfg.lower.constraints.bounds = struct('uMin', -.5, 'uMax', .5);
    cfg.lower.constraints.terminal = struct( ...
        'A', [0 1; 0 -1], 'b', [.1; .1]);

    %% C. Upper economic objective J_U and constraints
    % Upper cost: quadratic regulation and a linear progress reward.
    cfg.upper.cost = struct( ...
        'Q', eye(2), 'R', 1, ...
        'P', [7.464124567610356 4.0311288741492541; ...
         4.0311288741492541 7.5183209069165926], ...
        'stageLinear', struct('x', [5; 0], 'u', 0, 'xNext', [-5; 0]));
    % Stage progress reward: -5*(p_(k+1)-p_k).
    % Upper speed constraint: |v_(k+1)|<=0.4; position is unconstrained.
    cfg.upper.constraints.bounds = struct( ...
        'xMin', [-inf; -.4], 'xMax', [inf; .4]);

    %% D. Equilibrium manifold: [x_inf;u_inf] = [Zx;Zu]*theta_inf
    % Empty basis selects Z=null([I-A,-B]); a custom basis may be provided.
    cfg.steadyState = struct('basis', []);
    % To prescribe a basis: cfg.steadyState.basis=[Zx;Zu].
end
