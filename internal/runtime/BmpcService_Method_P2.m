classdef BmpcService_Method_P2 < BmpcService_Method_Base
    %BMPCSERVICE_METHOD_P2 Solve P2^M in reference coordinates.
    % Theta=M*Xi, U=D_L*x+H_L\(C_Theta*M)*Xi; M=I gives full P2.
    properties (SetAccess = private)
        core
        nominalQPRepository
        plan
        recoverTheta
    end
    methods
        function obj = BmpcService_Method_P2(core, repository, plan, recoverTheta)
            obj.core = core;
            obj.nominalQPRepository = repository;
            obj.plan = plan;
            obj.recoverTheta = recoverTheta;
        end

        function rec = solveUpper(obj, x)
            rec = bmpc_method_p2_solve(obj.core, obj.plan, x, obj.recoverTheta);
        end

        function rec = solveBlocked(obj, x, M)
            % Solve a supplied reference subspace M using the P2^M formulation.
            plan = obj.nominalQPRepository.reduced(M);
            rec = bmpc_method_p2_solve(obj.core, plan, x, obj.recoverTheta);
        end
    end
end

function rec = bmpc_method_p2_solve(core, plan, x, recoverTheta)
    % Plan owns the reference basis M: recover Theta=M*Xi after solving.
    % recoverTheta is the optional U-to-Theta mapping for diagnostics;
    % it is NOT the published numeric plan field ThetaSt.
    % The QP and Theta reconstruction must use the same prepared M.
    [nominal, U, b] = plan.solve(x);
    if ~nominal.accepted
        error('BilevelMPC:ReducedQPSolveFailed', 'Reduced problem failed at x=[%s].', num2str(x.'));
    end
    z = nominal.z;
    Theta = plan.view.referenceBasis * z;  % No inverse solve from physical PC input.
    nominal.alpha = [];
    % Evaluate inequality residuals with the solved QP right-hand side.
    nominal.upperLinearViolation = max([0; plan.view.A * z-b]);
    nominal.upperStabilityResidual = NaN;
    nominal.shiftedValue = NaN;
    rec = bmpc_physical_plan_record(core, x, U, Theta, bmpc_upper_objective(core.upper, x, U), nominal, recoverTheta);
end
