function r = bmpc_hf_step(d, solver, x)
    %BMPC_HF_STEP Feasible P2hf feedback in deviation coordinates.
    % Four ordered phases: current value, nominal endpoint, anchor/segment,
    % and independent physical acceptance. Early returns never invoke later phases.
    % This hot path is deliberately flat: all phases share core/options/input rows.
    persistent template
    core = d.core;
    if isempty(template)
        % Fixed evidence layout on every path, including early rejection.
        template = struct('accepted', false, 'status', 'not_started', 'x', [], ...
            'U', [], 'Uactual', [], 'TH', [], 'W', [], 'u', [], 'xnext', [], ...
            'value', [], 'anchor', [], 'p2', [], 'segment', [], ...
            'endpointValue', [], 'p2Certified', false, ...
            'valueCap', NaN, 'appliedWitnessCost', NaN, ...
            'appliedWitnessResidual', NaN, 'cascadeError', NaN, ...
            'referenceSpanError', NaN, 'linearViolation', NaN, ...
            'stageCost', NaN, 'maxLowerViolation', NaN, ...
            'maxUpperViolation', NaN);
    end
    r = template;
    r.x = x;

    %% A. Exact equilibrium: verify feasibility without numerical solves.
    if all(x == 0)
        U = zeros(d.q, 1);
        if max([0; [core.lower.A; core.upper.A] * U- ...
            [core.lower.b0; core.upper.b0]; ...
            core.lower.A * U-core.lower.b0]) > 0
            r.status = 'equilibrium_infeasible';
            return;
        end
        r.accepted = true;
        r.status = 'exact_equilibrium';
        r.U = U;
        r.Uactual = U;
        r.W = U;
        r.TH = U;
        r.u = zeros(core.dimensions.m, 1);
        r.xnext = zeros(core.dimensions.n, 1);
        r.value = struct('accepted', true, 'upper', 0, 'lower', 0, ...
            'source', 'analytic_unconstrained');
        r.valueCap = 0;
        r.appliedWitnessCost = 0;
        r.appliedWitnessResidual = 0;
        r.cascadeError = 0;
        r.referenceSpanError = 0;
        r.linearViolation = 0;
        return;
    end
    o = d.options;

    %% B. Current lower value: cap = alpha*lowerBound(V_L(e)).
    % External value service provides certified bounds or an original-QP fallback.
    r.value = solver.evaluateCurrentValue(x);
    if ~r.value.accepted
        r.status = 'current_lower_PL_failed';
        return;
    end
    cap = d.alpha * r.value.lower;
    capTol = o.CapAbsoluteTolerance + o.CapRelativeTolerance * r.value.upper;
    r.valueCap = cap;
    rows = d.hfInputRows;
    stateShift = rows.E * x; % Signed residual term, shared by all HF phases.

    %% C. Nominal P2M endpoint and physical successor-value witness.
    % External prepared P2M QP and lower-value endpoint solver.
    r.p2 = d.nominalBlocked.solve(x);
    if r.p2.accepted
        Up = d.DL * x + d.T * r.p2.z;
        yp = core.plant.A * x + core.plant.B * (core.plant.E0 * Up);
        r.endpointValue = solver.solveEndpoint(yp);
        ep = r.endpointValue;
        % Rejected endpoints need not contain W. Never inspect one before
        % ep.accepted; the anchor path remains available on a rejection.
        if ep.accepted
            gUp = max([0; rows.A * Up+stateShift-rows.b0]);
            gLp = max([0; core.lower.A * ep.W+(-core.lower.Bx) * yp-core.lower.b0]);
            r.p2Certified = gUp <= o.LinearTolerance && ...
                gLp <= o.LinearTolerance && ep.value <= cap + capTol;
        end
        if r.p2Certified
            U = Up;
            W = ep.W;
            r.status = 'P2_PL_certified';
            r.segment = struct('tau', 1, 'selectedWitness', 'optimized');
        end
    end

    %% D. Certified anchor and scalar feasible segment.
    % External HF anchor policy chooses analytic/ellipsoid/joint-QP fallback.
    if ~r.p2Certified
        r.anchor = solver.acquireAnchor(x, r.p2, cap, capTol);
        a = r.anchor;
        % Retain the original independent anchor certificate; rejected anchors
        % must not reach interpolation, reference recovery or physical acceptance.
        anchorOK = all(isfinite([a.U; a.W; a.value])) && ...
            a.kkt.primal <= o.LinearTolerance && ...
            a.dynamicsResidual <= 10 * o.LinearTolerance && ...
            a.value <= cap + capTol && (a.optimal || a.feasibilityCertified);
        if ~anchorOK
            r.status = 'anchor_not_certified';
            return;
        end
        if r.p2.accepted
            [U, W, rSegment] = bmpc_hf_segment(d, x, a, Up, cap, r.endpointValue, stateShift);
            r.segment = rSegment;
            r.status = [a.source, '_then_segment'];
        else
            U = a.U;
            W = a.W;
            r.status = 'anchor_retained_P2_failure';
        end
    end

    %% E. Recover the reference and independently verify applied input.
    % Stationarity map yields Theta; check physical rows and Lyapunov cap.
    % Prepared stationarity identities make the realized lower-MPC input
    % equal to U. No fake tracking-QP result or redundant Uactual copy is needed.
    xi = d.T' * (U - d.DL * x);
    TH = d.ThetaGain * xi;
    yactual = core.plant.A * x + core.plant.B * (core.plant.E0 * U);
    Jactual = bmpc_hf_witness_cost(d, W, yactual);
    linear = max([0; rows.A * U+stateShift-rows.b0; ...
    core.lower.A * W+(-core.lower.Bx) * yactual-core.lower.b0]);
    span = norm(TH - d.M * (d.M' * TH), inf);
    % Cascade mismatch is identically zero by the preparation-verified
    % reference identity. The original independently evaluated linear/cap/span
    % conditions remain mandatory here (not inferred from segment acceptance).
    r.accepted = linear <= o.LinearTolerance && Jactual <= cap + capTol && ...
        span <= 10 * o.LinearTolerance;
    r.U = U;
    r.Uactual = U;
    r.W = W;
    r.TH = TH;
    r.u = core.plant.E0 * U;
    r.xnext = yactual;
    r.appliedWitnessCost = Jactual;
    r.appliedWitnessResidual = Jactual - cap;
    r.cascadeError = 0;
    r.referenceSpanError = span;
    r.linearViolation = linear;
    if ~r.accepted
        r.status = 'final_check_failed';
    end
end
