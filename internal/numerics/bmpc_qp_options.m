function options = bmpc_qp_options(algorithm)
    %BMPC_QP_OPTIONS One quadprog numerical policy for the shared QP backend.
    options = optimoptions('quadprog', 'Display', 'off', 'Algorithm', algorithm, ...
        'ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-11, 'MaxIterations', 2000);
end
