classdef BmpcService_Method_P2h < BmpcService_Method_StabilizedBase
    %BMPCSERVICE_METHOD_P2H Solve the exact Lyapunov-constrained P2^M problem.
    % The joint QCQP enforces V_L(x+)-alpha*V_L(x)<=0.
    methods
        function obj = BmpcService_Method_P2h(core, valueService, methodSpec)
            if ~methodSpec.exact || methodSpec.feasible
                error('BMPC:StabilizedMethod', 'P2h requires the exact MethodSpec.');
            end
            obj@BmpcService_Method_StabilizedBase( ...
                core, valueService, methodSpec);
        end
    end
    methods (Static)
        function [model, evaluator] = prepareResources(model, qcqpOptions)
            % Prepare the exact-only fixed-reference value evaluator and
            % attach QCQP settings to the model used for solving/diagnostics.
            % In contrast, P2hf owns the offline value-map/anchor preparation.
            assert(isstruct(model) && isstruct(qcqpOptions), ...
                'BMPC:ExactResources', 'Exact resources require prepared model and QCQP options.');
            evaluator = BmpcService_Value_FixedReference(model);
            model.qcqpOptions = qcqpOptions;
        end
    end
    methods (Access = protected)
        function result = solveDeviation(obj, e)
            % The successor service owns the sole prepared V_L evaluator.
            % Exact QCQP needs only evaluateLowerValue(e), so no second
            % reference to the underlying lower-QP service is stored here.
            result = bmpc_exact_step(obj.successorValueService.model, ...
                obj.successorValueService, e);
        end
    end
end
