function [U, W, decision] = bmpc_hf_segment(d, x, anchor, Up, cap, endpoint, stateShift)
    %BMPC_HF_SEGMENT Choose the feasible interpolation toward nominal P2^M.
    % U(tau) = U_b + tau*(U_p-U_b), tau in [0,1].
    % Compare shifted and (if accepted) optimized successor witnesses; select
    % the best certified candidate without changing the final HF physical check.
    % Outputs: selected U, W and decision.{tau,selectedWitness}.

    %% A. Prepare shared geometry and costs for both witnesses.
    core = d.core;
    Xp = reshape(core.prediction.Abar * x + core.prediction.Bbar * Up, core.dimensions.n, core.dimensions.N);
    WpShift = [Up(core.dimensions.m+1:end); -core.terminal.K * Xp(:, end)];
    yb = core.plant.A * x + core.plant.B * core.plant.E0 * anchor.U;
    yp = core.plant.A * x + core.plant.B * core.plant.E0 * Up;
    if isfield(anchor, 'value') && isfinite(anchor.value)
        Jb = anchor.value;
    else
        Jb = bmpc_hf_witness_cost(d, anchor.W, yb);
    end
    % The input-inequality state term is computed once by the HF coordinator
    % and shared by endpoint, shifted/optimized segments, and final postcheck.
    rows = d.hfInputRows;
    % Precompute common affine/upper-objective terms for both witness choices.
    baseUpper = rows.A * anchor.U + stateShift - rows.b0;
    baseWitness = d.GW * anchor.W + d.EW * yb - d.hW;
    targetUpper = rows.A * Up + stateShift - rows.b0;
    uc = core.upper;
    f0 = 0.5 * anchor.U' * uc.H * anchor.U + anchor.U' * (uc.Cx * x + uc.f0) + 0.5 * x' * uc.Y * x + uc.linearAtX' * x;
    shared = struct('g0', [baseUpper; baseWitness], ...
        'upperNext', targetUpper, 'upperAtAnchor', f0);

    %% B. Shifted witness: conservative default feasible segment.
    shifted = hf_one_segment(d, x, anchor, Up, cap, WpShift, false, yb, yp, Jb, NaN, stateShift, shared);
    choice = shifted;
    selection = 'shifted';

    %% C. Optimized witness: compare only for an accepted endpoint.
    if ~isempty(endpoint) && endpoint.accepted
        candidate = hf_one_segment(d, x, anchor, Up, cap, endpoint.W, true, yb, yp, Jb, endpoint.value, stateShift, shared);
        if candidate.valid && ...
                candidate.upperCost <= shifted.upperCost && candidate.tau >= shifted.tau
            choice = candidate;
            selection = 'optimized';
        end
    end
    % Only the chosen physical input/witness and two scalar decisions leave the
    % interpolation service. Candidate comparisons stay local to this function.

    %% D. Publish the selected candidate (without diagnostic duplication).
    U = choice.U;
    W = choice.W;
    decision = struct('tau', choice.tau, 'selectedWitness', selection);
end

% One candidate: feasible scalar interval, endpoint promotion, physical check.
% Kept as one helper to avoid passing/packing another shared structure.
function a = hf_one_segment(d, x, anchor, Up, cap, Wp, enhanced, yb, yp, J0, knownEndpointCost, stateShift, shared)
    %ONE_SEGMENT Select the largest tau for which the segment remains feasible.
    % The endpoint witness must satisfy the selected successor inequalities.
    core = d.core;
    rows = d.hfInputRows;
    Ub = anchor.U;
    Wb = anchor.W;
    g0 = shared.g0;
    g1 = [shared.upperNext; d.GW * Wp+d.EW * yp-d.hW];
    % Affine constraints g(tau)=g0+tau*(g1-g0) yield a direct tau limit.

    %% 1. Linear inequality bound.
    dg = g1 - g0;
    tlin = 1;
    idx = dg > 0;
    if enhanced
        % A linear row satisfied at both endpoints holds along the segment.
        idx = idx & g1 > d.options.LinearTolerance;
    end
    if any(idx)
        tlin = max(0, min([1; -g0(idx) ./ dg(idx)]));
    end
    % The witness inequality is qa*tau^2+qb*tau+qc<=0.
    % Compute its feasible interval algebraically.

    %% 2. Condense the successor witness value.
    dW = Wp - Wb;
    dy = yp - yb;
    qa = 0.5 * (dW' * (core.lower.H * dW) + 2 * dW' * (core.lower.Cx * dy) + dy' * (core.lowerValue.modifiedLowerY * dy));
    qb = Wb' * core.lower.H * dW + dW' * core.lower.Cx * yb + Wb' * core.lower.Cx * dy + yb' * core.lowerValue.modifiedLowerY * dy;
    qc = J0 - cap;
    % Since g(0)<=0, the feasible scalar interval starts at zero.

    %% 3. Scalar quadratic feasible interval.
    if qc > 0
        tq = 0; % Tolerance-level feasible anchor; do not enlarge the target.
    elseif qa == 0
        if qb > 0
            tq = max(0, -qc / qb);
        else
            tq = Inf;
        end
    else
        disc = max(0, qb * qb - 4 * qa * qc);
        root = sqrt(disc);
        if qb >= 0
            den = qb + root;
            if den == 0
                tq = 0;
            else
                tq = max(0, -2 * qc / den);
            end
        else
            tq = max(0, (-qb + root) / (2 * qa));
        end
    end
    tau = max(0, min([1, tlin, tq]));
    if tau > 0 && tau < 1
        tau = tau * (1 - 1e-10);
    end % fixed arithmetic retreat, not iteration
    % The shifted witness is never an accepted optimized endpoint. Only
    % the optimized candidate needs the endpoint value/cap comparison.

    %% 4. Endpoint promotion, only for accepted optimized witnesses.
    if enhanced
        if isfinite(knownEndpointCost)
            endpointCost = knownEndpointCost;
        else
            endpointCost = bmpc_hf_witness_cost(d, Wp, yp);
        end
        endpointTol = d.options.CapAbsoluteTolerance + ...
            d.options.CapRelativeTolerance * max(0, cap / d.alpha);
        endpointAccepted = max([0; g1]) <= d.options.LinearTolerance && ...
            endpointCost <= cap + endpointTol;
        if endpointAccepted
            tau = 1;
        end % anchor has already been solved; no pre-pass
    end

    %% 5. Recheck the actual interpolated candidate.
    U = Ub + tau * (Up - Ub);
    W = Wb + tau * dW;
    y = core.plant.A * x + core.plant.B * core.plant.E0 * U;
    % The condensed interpolation polynomial is used to select the step;
    % the final applied value is independently recomputed in bmpc_hf_step.
    J = J0 + tau * qb + tau * tau * qa;
    if ~isfinite(J) || J < -1e-10 * max(1, abs(J0))
        J = bmpc_hf_witness_cost(d, W, y);
    end
    g = [rows.A * U+stateShift-rows.b0; d.GW * W+d.EW * y-d.hW];
    uc = core.upper;
    % No anonymous objective handle is needed inside the repeated candidate check.
    fAnchor = shared.upperAtAnchor;
    tol = d.options.CapAbsoluteTolerance + d.options.CapRelativeTolerance * max(0, cap / d.alpha);
    fU = 0.5 * U' * uc.H * U + U' * (uc.Cx * x + uc.f0) + 0.5 * x' * uc.Y * x + uc.linearAtX' * x;
    valid = all(isfinite([U; W; y; J])) && max([0; g]) <= d.options.LinearTolerance && ...
        J <= cap + tol && fU <= fAnchor + d.options.KKTTolerance * max(1, abs(fAnchor));
    % Retain the certified anchor when interpolation is rejected.

    %% 6. Retain the already-certified anchor on rejection.
    if ~valid
        U = Ub;
        W = Wb;
        tau = 0;
        fU = fAnchor;
    end
    % The anchor remains feasible when tau=0.
    % Candidate-only quantities (cost/feasibility) are compared locally;
    % they are not attached to the HF StepResult or public evidence.
    a = struct('U', U, 'W', W, 'tau', tau, 'valid', valid, 'upperCost', fU);
end
