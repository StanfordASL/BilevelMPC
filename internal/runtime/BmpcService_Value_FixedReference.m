classdef BmpcService_Value_FixedReference < handle
    %BMPCSERVICE_VALUE_FIXEDREFERENCE Evaluate V_L for a fixed tracking reference.
    % V_L(e)=min_W J_L(W;e), subject to the original lower inequalities.
    % The underlying BmpcService_QP_OriginalLower owns the shared factorization.
    properties (SetAccess = private)
        model
    end
    methods
        function obj = BmpcService_Value_FixedReference(model)
            obj.model = model;
        end

        function value = evaluateLowerValue(obj, e)
            % e = x - x_inf: the fixed-reference value uses deviation coordinates.
            value = bmpc_value_lower_bounds(obj.model, e);
        end
    end
end
