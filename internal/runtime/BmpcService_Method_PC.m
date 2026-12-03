classdef BmpcService_Method_PC < BmpcService_Method_Base
    %BMPCSERVICE_METHOD_PC Solve centralized MPC directly in physical U.
    % min_U F_U(U;x), subject to lower and upper physical constraints.
    properties (SetAccess = private)
        core
        plan
        recoverTheta
    end
    methods
        function obj = BmpcService_Method_PC(core, plan, recoverTheta)
            obj.core = core;
            obj.plan = plan;
            obj.recoverTheta = recoverTheta;
        end

        function rec = solveUpper(obj, x)
            core = obj.core;
            plan = obj.plan;
            recoverTheta = obj.recoverTheta;
            [nominal, U] = plan.solve(x);
            if ~nominal.accepted
                error('BilevelMPC:CentralQPSolveFailed', 'Centralized QP failed at x=[%s].', num2str(x.'));
            end
            % PC bypasses lower tracking: it has no selected Theta.
            % ThetaSt(U;x) is only a diagnostic inverse of the stationarity
            % mapping when Ctheta is nonsingular (Assumption 1).
            rec = bmpc_physical_plan_record(core, x, U, [], ...
                bmpc_upper_objective(core.upper, x, U), nominal, recoverTheta);
        end

    end
end
