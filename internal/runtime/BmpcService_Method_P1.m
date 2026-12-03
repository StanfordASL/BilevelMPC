classdef BmpcService_Method_P1 < BmpcService_Method_Base
    %BMPCSERVICE_METHOD_P1 Solve P1 by SQP with the constrained lower MPC.
    % min_Theta F_U(U_L*(Theta,x);x), subject to upper-level constraints.
    properties (SetAccess = private)
        core
        lowerQPService
        recoverTheta
        solverSettings
    end
    methods
        function obj = BmpcService_Method_P1(core, lowerQPService, recoverTheta, solverSettings)
            obj.core = core;
            obj.lowerQPService = lowerQPService;
            obj.recoverTheta = recoverTheta;
            obj.solverSettings = solverSettings;
        end

        function rec = solveUpper(obj, x, varargin)
            compiledCore = obj.core;
            lowerQPService = obj.lowerQPService;
            solverSettings = obj.solverSettings;
            recoverTheta = obj.recoverTheta;
            Phi0 = [];
            if ~isempty(varargin)
                assert(numel(varargin) == 1, 'BMPC:P1Seed', 'Supply at most one P1 initial reference.');
                Phi0 = varargin{1};
            end
            result = bmpc_p1_sqp(compiledCore, lowerQPService, x, Phi0, solverSettings);
            rec = bmpc_physical_plan_record(compiledCore, x, result.U, result.Theta, result.value, result.info, recoverTheta);
            rec.accepted = result.accepted;
            rec.status = result.status;
        end

    end
end
