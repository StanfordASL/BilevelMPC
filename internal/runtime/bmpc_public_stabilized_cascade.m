function result = bmpc_public_stabilized_cascade(methodService, mode, x)
    % Publish one physical P2h/P2hf result directly; no intermediate adapter.
    % This preserves the public fields/order and keeps full solver evidence.
    % Timing ends before public-result formatting, as for nominal feedback.
    feedbackClock = tic;
    raw = methodService.solveUpper(x(:));
    elapsedMs = 1000 * toc(feedbackClock);
    accepted = logical(raw.accepted);
    result = struct('accepted', accepted, 'status', raw.status, ...
        'u', [], 'U', [], 'Theta', [], ...
        'trackingMode', mode, 'referenceBypass', false, ...
        'p2Certified', false, 'cascadeError', raw.cascadeError, ...
        'timing_ms', elapsedMs, 'stageCost', NaN, 'currentLowerValue', NaN, ...
        'maxLowerViolation', NaN, 'maxUpperViolation', NaN, ...
        'evidence', bmpc_public_stabilized_evidence(raw));
    if ~accepted
        return;
    end
    % The accepted physical StepResult has this fixed required schema.
    result.u = raw.u;
    result.U = raw.Uactual;
    result.Theta = raw.TH;
    % p2Certified is true only for the unmodified nominal P2 endpoint
    % accepted by the HF fast path; false does not imply an unsafe input.
    % Exact P2h returns false even for an accepted, Lyapunov-checked step.
    result.p2Certified = logical(raw.p2Certified);
    result.stageCost = raw.stageCost;
    result.currentLowerValue = raw.value.upper;
    result.maxLowerViolation = raw.maxLowerViolation;
    result.maxUpperViolation = raw.maxUpperViolation;
end

function evidence = bmpc_public_stabilized_evidence(raw)
    % One public evidence vocabulary for StepResults with both sequences.
    % The raw Method StepResult and numerical solvers retain their internal
    % fields; only the public-facing copy is normalized.
    evidence = raw;
    if isfield(raw, 'U')
        evidence.Uplan = raw.U;
        evidence = rmfield(evidence, 'U');
    end
    if isfield(raw, 'Uactual')
        evidence.Uact = raw.Uactual;
        evidence = rmfield(evidence, 'Uactual');
    end
    if isfield(raw, 'TH')
        evidence.Theta = raw.TH;
        evidence = rmfield(evidence, 'TH');
    end
end
