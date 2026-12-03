function r = bmpc_nominal_applied_step(core, lowerService, x, method, plan, tolerance)
    %BMPC_NOMINAL_APPLIED_STEP Validate a nominal plan and apply it physically.
    % P2/P2M reconstruct a reference Theta by lower stationarity.
    % PH uses fixed-reference lower tracking; P1/P2/P2M apply the chosen Theta
    % through constrained lower tracking; PC applies the optimized U directly.
    x = x(:);
    % A rejected upper plan never reaches the physical tracking QP.
    if ~plan.info.accepted || ~plan.accepted
        r = empty_feedback_result();
        r.status = 'upper_qp_rejected';
        return;
    end
    U = plan.U;
    Theta = plan.Theta;
    U = U(:);
    policy = method.trackingPolicy;
    % Return the physical first input and its full-horizon trajectory.
    r = empty_feedback_result();
    l = core.lower;
    if strcmp(policy, 'direct-input')
        applied = U;
        Theta = [];
        r.referenceBypass = true;
    elseif strcmp(policy, 'reuse-lower')
        % Reuse the constrained lower optimum for the PH feedback input.
        applied = U;
        Theta = Theta(:);
    else
        if isempty(Theta)
            Theta = l.Ctheta \ (l.H * U + l.Cx * x + l.f0);
        end
        Theta = Theta(:);
        if any(~isfinite(Theta))
            r.status = 'reference_unverifiable';
            return;
        end
        if strcmp(method.family, 'reduced')
            % One physical lower-QP gradient serves both the stationarity
            % residual and its relative scale; retain the original checks.
            lowerGradient = l.H * U + l.Cx * x + l.f0;
            stationarity = lowerGradient - l.Ctheta * Theta;
            scale = max(1, norm(lowerGradient, inf));
            if norm(stationarity, inf) > 1e-8 * scale
                r.status = 'reference_unverifiable';
                return;
            end
        end
        tracked = lowerService.solve(x, Theta);
        if ~tracked.accepted
            r.status = 'tracking_failed';
            return;
        end
        applied = tracked.z;
        r.cascadeError = norm(applied - U, inf);
        if r.cascadeError > tolerance * max(1, norm(U, inf))
            r.status = 'tracking_failed';
            return;
        end
    end
    p = core.plant;
    lowerRows = core.lower;
    upperRows = core.upper;
    u = p.E0 * applied;
    xnext = p.A * x + p.B * u;
    r.maxLowerViolation = max([0; lowerRows.A * applied-lowerRows.b0-lowerRows.Bx * x]);
    r.maxUpperViolation = max([0; upperRows.A * applied-upperRows.b0-upperRows.Bx * x]);
    r.stageCost = BmpcEconomicStageCost(core.upper, x, u, xnext, core.steady.x, core.steady.u);
    r.appliedU = applied;
    r.u = u;
    r.accepted = true;
    r.status = 'completed';
end

function r = empty_feedback_result()
    % Common, immutable layout; live evidence uses MATLAB copy-on-write.
    persistent template
    if isempty(template)
        % Nominal-only scratch fields. The public adapter owns timing and
        % immutable evidence directly; nominal feedback has no lower-value cap.
        template = struct('appliedU', [], 'referenceTheta', [], ...
            'accepted', false, 'status', 'not_started', 'u', [], ...
            'stageCost', NaN, 'cascadeError', NaN, ...
            'maxLowerViolation', NaN, 'maxUpperViolation', NaN, ...
            'referenceBypass', false);
    end
    r = template;
end
