classdef BmpcService_Method_Base < handle
    %BMPCSERVICE_METHOD_BASE Upper optimization interface for an MPC method.
    % Each method returns a feasible or rejected upper-input plan.
    methods
        function rec = solveFeedbackPlan(obj, x)
            rec = obj.solveUpper(x);
        end

        function close(~)
            % Default release operation for methods without prepared resources.
        end
    end
end
