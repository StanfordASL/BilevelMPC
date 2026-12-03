classdef BmpcService_Value_Successor < handle
    %BMPCSERVICE_VALUE_SUCCESSOR Evaluate the lower value and decrease certificate.
    % One prepared value evaluator per law: exact QP or verified HF map.
    % The HF anchor is owned here and deleted on close; exact borrows the
    % fixed-reference lower-QP service without taking over its lifetime.
    properties (SetAccess = private)
        model
        Ueq
        ThetaEq
        certificate
        ratio
        decreaseMin
    end
    properties (Access = private)
        valueEvaluator
        anchorSolver
    end
    methods
        function obj = BmpcService_Value_Successor(model, valueEvaluator, anchorSolver, ...
                Ueq, ThetaEq, certificate, ratio, decreaseMin)
            % Both exact and HF evaluators implement evaluateLowerValue(e).
            assert(isobject(valueEvaluator) && ismethod(valueEvaluator, 'evaluateLowerValue'), ...
                'BMPC:SuccessorValueProvider', 'A prepared lower-value evaluator is required.');
            obj.model = model;
            obj.valueEvaluator = valueEvaluator;
            obj.anchorSolver = anchorSolver;
            obj.Ueq = Ueq;
            obj.ThetaEq = ThetaEq;
            obj.certificate = certificate;
            obj.ratio = ratio;
            obj.decreaseMin = decreaseMin;
        end

        function value = evaluateLowerValue(obj, e)
            value = obj.valueEvaluator.evaluateLowerValue(e);
        end

        function solver = feasibleAnchor(obj)
            % Borrow the HF anchor without transferring ownership or lifetime.
            % Exact has no anchor; close() invalidates the HF borrow contract.
            if isempty(obj.anchorSolver) || ~isvalid(obj.anchorSolver)
                error('BMPC:SuccessorAnchorUnavailable', ...
                    'The feasible successor anchor is absent or has been closed.');
            end
            solver = obj.anchorSolver;
        end

        function close(obj)
            % Release the prepared feasible-anchor solver when closing the law.
            % The Method borrows this handle; repeated Law.close is harmless.
            if ~isempty(obj.anchorSolver) && isvalid(obj.anchorSolver)
                delete(obj.anchorSolver);
            end
            obj.anchorSolver = [];
        end
    end
end
