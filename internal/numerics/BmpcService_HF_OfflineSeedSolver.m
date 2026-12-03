classdef BmpcService_HF_OfflineSeedSolver < handle
    %BMPCSERVICE_HF_OFFLINESEEDSOLVER Lower-QP-only service for offline seeds.
    % No critical-region map is available while that map is being constructed.
    % A seed rollout cannot instantiate the production Explicit value owner.
    properties (SetAccess = private)
        model
        anchorPolicy
    end
    methods
        function obj = BmpcService_HF_OfflineSeedSolver(model)
            obj.model = model;
            assert(strcmp(char(model.options.AnchorMethod), 'analytic'), ...
                'BMPC:ValueMapSeeds', 'Seed rollout must use its deterministic analytic anchor policy.');
            obj.anchorPolicy = BmpcService_HF_AnchorPolicy(model);
        end

        function v = evaluateCurrentValue(obj, x)
            v = bmpc_value_lower_bounds(obj.model, x);
        end

        function a = solveEndpoint(obj, y)
            a = bmpc_value_lower_solve(obj.model, y);
        end

        function a = acquireAnchor(obj, x, p2, cap, capTol)
            a = obj.anchorPolicy.acquireAnchor(x, p2, cap, capTol);
        end
    end
end
