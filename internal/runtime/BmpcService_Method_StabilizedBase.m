classdef (Abstract) BmpcService_Method_StabilizedBase < BmpcService_Method_Base
    %BMPCSERVICE_METHOD_STABILIZEDBASE Shared applied-feedback checks for P2h/P2hf.
    % Restore physical x,U,Theta and verify lower tracking and Lyapunov decrease.
    properties (SetAccess = private)
        core
        successorValueService
        methodSpec
    end
    methods
        function obj = BmpcService_Method_StabilizedBase(core, valueService, methodSpec)
            if ~methodSpec.stabilizing
                error('BMPC:StabilizedMethod', 'Stabilized Method requires h/hf MethodSpec.');
            end
            obj.core = core;
            obj.successorValueService = valueService;
            obj.methodSpec = methodSpec;
            % The core owns the local proof; the prepared successor model
            % owns exact-only QCQP options used for numerical diagnostics.
        end

        function rec = solveUpper(obj, x)
            % The explicit local-domain guard applies only to the given-
            % polytope/local-quadratic policy. An invariant-terminal law
            % evaluates the ORIGINAL constrained successor value outside
            % the local LQR proof; the latter is diagnostic evidence only.
            x = x(:);
            BmpcService_Method_StabilizedBase.assertLocalExecutionDomain( ...
                obj.core, obj.successorValueService.certificate, x);
            e = x - obj.core.target.x(:);
            deviation = obj.solveDeviation(e);
            rec = bmpc_stabilized_physical_result( ...
                obj.core, obj.successorValueService, obj.methodSpec, x, deviation);
        end

        function close(obj)
            % Release prepared successor-value numerical resources.
            obj.successorValueService.close();
        end
    end
    methods (Static)
        function assertLocalExecutionDomain(core, successorCertificate, x)
            % A local-LQR proof alone must never restrict a constrained-
            % value controller. Only the explicitly local terminal policy
            % requires the initial state to lie in its certified sublevel.
            if ~strcmp(core.terminal.method, 'dare-given-polytope')
                return;
            end
            assert(isfield(core, 'local') && ~isempty(core.local.certificate), ...
                'BMPC:LocalProofRequired', ...
                'A local-quadratic stabilized law requires its local LQR proof.');
            e = x(:) - core.target.x(:);
            gamma = successorCertificate.rho / 2;
            if e.' * core.local.certificate.valueMatrix * e > ...
                    gamma + 1e-10 * max(1, gamma)
                error('BilevelMPC:OutsideCertifiedSet', ...
                    'State is outside the certified local Lyapunov level.');
            end
        end
    end
    methods (Abstract, Access = protected)
        result = solveDeviation(obj, e)
    end
end
