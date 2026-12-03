classdef BmpcService_Method_PH < BmpcService_Method_Base
    %BMPCSERVICE_METHOD_PH Track the optimal steady-state reference.
    % Theta=1_N kron theta_inf; U=U_L*(Theta,x) for the constrained lower MPC.
    properties (SetAccess = private)
        core
        lowerQPService
        thetaSteady
        recoverTheta
        constraintTolerance
    end
    methods
        function obj = BmpcService_Method_PH(core, lowerQPService, thetaSteady, ...
                recoverTheta, constraintTolerance)
            obj.core = core;
            obj.lowerQPService = lowerQPService;
            obj.thetaSteady = thetaSteady;
            obj.recoverTheta = recoverTheta;
            obj.constraintTolerance = constraintTolerance;
        end

        function rec = solveUpper(obj, x)
            compiledCore = obj.core;
            ThetaSteady = obj.thetaSteady;
            recoverTheta = obj.recoverTheta;
            C_Theta = compiledCore.lower.Ctheta;
            G_L = compiledCore.lower.A;
            constraintTolerance = obj.constraintTolerance;
            [~, U, value, info] = bmpc_original_lower_diagnostic( ...
                compiledCore, obj.lowerQPService, x, ThetaSteady, constraintTolerance);
            rec = bmpc_physical_plan_record(compiledCore, x, U, ThetaSteady, value, info, recoverTheta);
            % Inverse-reference diagnostics require nonsingular C_Theta.
            rec.ThetaStKKT = [];
            rec.ThetaStNumericalDiscrepancy = NaN;
            % A nonempty inverse map is the unique source of this capability.
            if ~isempty(recoverTheta)
                rec.ThetaStKKT = ThetaSteady - C_Theta \ (G_L' * info.activeMultipliersUsed);
                rec.ThetaStNumericalDiscrepancy = norm(rec.ThetaSt - rec.ThetaStKKT, inf);
            end
            rec.activeSet = info.activeSet;
            rec.activeBySlack = info.activeBySlack;
            rec.activeByMultiplierRaw = info.activeByMultiplierRaw;
            rec.activeByMultiplier = info.activeByMultiplier;
            rec.rejectedMultiplierRows = info.rejectedMultiplierRows;
            rec.activeNormalizedResidual = info.activeNormalizedResidual;
            rec.activeMultipliers = info.activeMultipliers;
            rec.activeMultipliersUsed = info.activeMultipliersUsed;
            rec.stationarityResidual = info.stationarityResidual;
            rec.thresholdedStationarityResidual = info.thresholdedStationarityResidual;
            rec.complementarityResidual = info.complementarityResidual;
            rec.upperFeasible = rec.maxUpperViolation <= 10 * constraintTolerance;
        end

        function rec = solveFeedbackPlan(obj, x)
            lowerQPService = obj.lowerQPService;
            ThetaSteady = obj.thetaSteady;
            % Apply the lower-QP optimum directly for fixed-reference tracking.
            tracked = lowerQPService.solve(x, ThetaSteady);
            if ~tracked.accepted
                error('BilevelMPC:LowerQPSolveFailed', 'Lower QP failed at x=[%s].', num2str(x.'));
            end
            rec = struct('accepted', true, 'U', tracked.z, 'Theta', ThetaSteady, ...
                'info', struct('accepted', true));
        end

    end
end
