classdef BmpcService_QP_NominalPlan < handle
    %BMPCSERVICE_QP_NOMINALPLAN State-parametric upper quadratic program.
    % U=D*x+T*z, min_z 0.5*z'*H*z+p(x)'*z, subject to A*z<=b(x).
    % Evaluate the affine QP and solve by the analytic shortcut or quadprog.
    properties (SetAccess = private)
        view
        cache
    end
    properties (Access = private)
        options
    end
    methods (Static)
        function plan = prepare(view, options)
            % Factor the constant quadratic metric at preparation.
            cache = bmpc_prepare_dense_qp(view.H, view.A, view.H, 'active-set');
            plan = BmpcService_QP_NominalPlan(view, options, cache);
        end
    end
    methods
        function obj = BmpcService_QP_NominalPlan(view, options, preparedCache)
            obj.view = view;
            obj.options = options;
            obj.cache = preparedCache;
        end

        function [result, U, b] = solve(obj, x)
            x = x(:);
            assert(numel(x) == obj.view.stateDimension && all(isfinite(x)), ...
                'BMPC:NominalPlanState', 'Nominal QP state has invalid dimensions.');
            % Compute the state-dependent linear cost and inequality RHS.
            view = obj.view;
            affine = view.affine;
            f = affine.Fx * x + affine.f0;
            % Return the actual inequality RHS for residual evaluation.
            b = affine.b0 + affine.Bx * x;
            result = bmpc_dense_qp(obj.cache, f, b, obj.options);
            % Reconstruct the physical input U=D*x+T*z.
            U = [];
            if nargout >= 2 && ~isempty(result.z)
                U = view.T * result.z + view.D * x;
            end
        end
    end
end
