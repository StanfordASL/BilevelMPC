function solve = BilevelMPCOfflineQP(qp, options)
    %BILEVELMPCOFFLINEQP Prepare one exported nominal QP for an offline state sweep.
    %   solve=BilevelMPCOfflineQP(P2.reducedQP(M));
    %   result=solve(x);           % accepted, z, and stacked U if accepted
    %
    % P2.reducedQP(M) exports the reduced P_2^M mathematical QP; this function
    % prepares its constant H/A matrices once and changes only f(x), b(x).
    % The returned result is a nominal optimization candidate, NOT evidence
    % that a lower-level cascade or Lyapunov decrease was certified.
    % An optional solver-options struct keeps the caller's numerical settings.
    if nargin < 2
        options = bmpc_solver_options();
    end
    % Solve the state-parametric QP using the prepared P2 coefficients.
    % Return the optimized physical U and numerical acceptance evidence.
    plan = BmpcService_QP_NominalPlan.prepare(qp, options);
    solve = @evaluate;

    function result = evaluate(x)
        [result, U] = plan.solve(x);
        if result.accepted
            result.U = U;
        end
    end
end
