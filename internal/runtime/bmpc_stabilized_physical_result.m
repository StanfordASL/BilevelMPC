function r = bmpc_stabilized_physical_result(core, successorValueService, method, x, r)
    %BMPC_STABILIZED_PHYSICAL_RESULT Check stabilized feedback in physical units.
    % Numerical work and local-domain checks are performed by the paper Method.
    % This adapter restores coordinates and applies independent
    % physical acceptance postchecks; it never selects exact vs hf algorithms.
    target = core.target;
    steady = core.steady;
    isFeasible = method.feasible;
    isExact = method.exact;
    x = x(:);
    % Translate one fixed h/hf result schema at the coordinate boundary.
    r = bmpc_restore_physical_step(r, x, successorValueService, target, isFeasible);
    if isempty(r.U)
        return;
    end
    r.upperObjective = bmpc_upper_objective(core.upper, x, r.U);
    r.f = r.upperObjective; % Both h and hf report the configured physical upper objective.
    if r.accepted
        r.stageCost = BmpcEconomicStageCost(core.upper, x, r.u, r.xnext, steady.x, steady.u);
        l = core.lower;
        u = core.upper;
        r.maxLowerViolation = max([0; l.A * r.Uactual-l.b0-l.Bx * x]);
        r.maxUpperViolation = max([0; u.A * r.Uactual-u.b0-u.Bx * x]);
        physicalTol = successorValueService.model.options.LinearTolerance * ...
            max([1; abs(l.b0+l.Bx * x); abs(u.b0+u.Bx * x)]);
        if max(r.maxLowerViolation, r.maxUpperViolation) > physicalTol
            r.accepted = false;
            r.status = 'physical_postcheck_failed';
        end
    end
    if isExact
        % Exact and diagnostic output use the SAME prepared QCQP options.
        % The feasible HF branch has no QCQP options and does not read them.
        r.info = struct('accepted', r.accepted, 'status', r.status, 'solver', r.solver, ...
            'exitflag', r.qcqp.exitflag, 'qcqp', r.qcqp, ...
            'qcqpOptions', successorValueService.model.qcqpOptions, ...
            'upperStabilityResidual', r.appliedWitnessResidual);
    end
end

function r = bmpc_restore_physical_step(r, x, successorValueService, target, isFeasible)
    %BMPC_RESTORE_PHYSICAL_STEP Map deviation variables to physical x, U, and Theta.
    % Both numerical branches return the same fixed deviation-coordinate fields.
    % Rejections keep all result fields present (possibly empty). This adapter
    % performs no solver selection, witness evaluation or postcheck.
    r.x = x;
    r.coordinateFrame = 'physical';
    if isempty(r.U)
        return;
    end
    r.U = r.U + successorValueService.Ueq;
    if ~isempty(r.W)
        r.W = r.W + successorValueService.Ueq;
    end
    if ~isempty(r.Uactual)
        r.Uactual = r.Uactual + successorValueService.Ueq;
    end
    if ~isempty(r.TH)
        r.TH = r.TH + successorValueService.ThetaEq;
    end
    if ~isempty(r.u)
        r.u = r.u + target.u(:);
    end
    if ~isempty(r.xnext)
        r.xnext = r.xnext + target.x(:);
    end
    % A rejected explicit endpoint may carry no y/W at all. Translate only
    % an accepted witness; the anchor path can still produce an applied U.
    if isFeasible && ~isempty(r.endpointValue) && r.endpointValue.accepted
        r.endpointValue.y = r.endpointValue.y + target.x(:);
        r.endpointValue.W = r.endpointValue.W + successorValueService.Ueq;
    end
end
