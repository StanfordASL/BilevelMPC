classdef BmpcService_Runtime_Executor < handle
    %BMPCSERVICE_RUNTIME_EXECUTOR Bind prepared Methods and publish physical feedback.
    % law.upper plans a trajectory; law.cascade returns the applied physical input.
    properties (SetAccess = private)
        methodSpec
        core
        methodService
        publicMetadata
    end
    properties (Access = private)
        lowerQPService
        constraintTolerance
    end
    methods
        function obj = BmpcService_Runtime_Executor(methodSpec, core, lowerQPService, ...
                methodService, constraintTolerance, publicMetadata)
            % The public runtime needs only the physical constraint tolerance.
            assert(isnumeric(constraintTolerance) && isreal(constraintTolerance) && ...
                isscalar(constraintTolerance) && isfinite(constraintTolerance) && constraintTolerance > 0, ...
                'BMPC:RuntimeTolerance', 'Expected a positive finite scalar constraint tolerance.');
            obj.methodSpec = methodSpec;
            obj.core = core;
            obj.lowerQPService = lowerQPService;
            obj.methodService = methodService;
            obj.constraintTolerance = constraintTolerance;
            obj.publicMetadata = publicMetadata;
        end

        function law = bindPublicLaw(obj)
            % Bind the public upper, lower, and cascade operations.
            name = obj.methodSpec.name;
            % Stabilized methods already return independently checked physical
            % results. Publish directly, without an intermediate feedback struct.
            [trackingMode, isDirectInput] = public_tracking_policy(obj.methodSpec.trackingPolicy);
            if obj.methodSpec.stabilizing
                assert(~isDirectInput, 'BMPC:TrackingPolicy', ...
                    'A stabilizing method must not bypass the lower MPC.');
                applied = @(x)bmpc_public_stabilized_cascade( ...
                    obj.methodService, trackingMode, x);
            else
                % One nominal feedback adapter, without an extra function handle
                % and a second private-method-to-public conversion boundary.
                applied = @(x)obj.solveCascadeNominal( ...
                    trackingMode, isDirectInput, x);
            end

            % P1 accepts an optional initial reference for its local SQP solve.
            if strcmp(name, 'P1')
                upperLaw = @(x, varargin)bmpc_public_upper_record( ...
                    obj.core, name, x, obj.methodService.solveUpper(x, varargin{:}));
            else
                upperLaw = @(x)bmpc_public_upper_record(obj.core, name, x, obj.methodService.solveUpper(x));
            end
            law = struct('upper', upperLaw, ...
                'lower', @(x, varargin)obj.solveLower(x, pick_reference(varargin)), ...
                'cascade', applied, 'close', @()obj.close());
            law.simulation = obj.publicMetadata.simulation;
            % Stable, lightweight public introspection: no QP solve.
            % PH/P1/PC do not own a stationarity-reduced reference basis.
            law.method = name;
            if obj.methodSpec.requiresInverse
                law.referenceBasis = @()obj.publicMetadata.blockingMatrix;
            else
                law.referenceBasis = @()[];
            end
            % The nominal alpha/gamma are reporting thresholds, NOT a
            % decrease constraint; keep this distinction explicit.
            law.decreaseSettings = @()obj.publicMetadata.decreaseSettings;
            % Unlike decreaseSettings, this accessor is always about the
            % reporting thresholds (including nominal methods). It never
            % computes a QP and does not imply a certified local region.
            law.evaluationSettings = @()obj.publicMetadata.evaluationSettings;
            % F1/U3 local LQR proof is a physical-Core quantity, independent
            % of the G successor-value certificate. Not every problem has a
            % local proof; the explicit accessor returns [] in that case.
            localLqrProof = [];
            if isfield(obj.core, 'local') && isstruct(obj.core.local) && ...
                    isfield(obj.core.local, 'certificate')
                localLqrProof = obj.core.local.certificate;
            end
            law.localLqrCertificate = @()localLqrProof;
            % Provide optional gap bounds, blocked QPs, and successor-value diagnostics.
            if ismember(name, {'P2', 'P2M'})
                % P2/P2M Method already owns the prepared nominal QP repository.
                % Public QP view handles borrow it; Runtime holds no second copy.
                % Delta bounds the loss relative to the full-reference P2 optimum.
                deltaCertificate = BmpcService_Certificate_Delta(obj.core);
                law.Delta = @(x, varargin)bmpc_public_delta(obj.methodService, deltaCertificate, name, x, 0, varargin{:});
                law.Delta_ep = @(x, epsilon, varargin)bmpc_public_delta(obj.methodService, deltaCertificate, name, x, epsilon, varargin{:});
                if strcmp(name, 'P2')
                    law.blocked = @(x, Mnew)bmpc_public_upper_record(obj.core, 'P2M', x, ...
                        obj.methodService.solveBlocked(x, Mnew));
                    law.reducedQP = @(varargin)obj.methodService.nominalQPRepository.paperView(varargin{:});
                    law.inputSubspaceQP = @(T)obj.methodService.nominalQPRepository.inputSubspaceView(T);
                else
                    % A fixed P2M law publishes the basis used by its prepared
                    % solver plan, not a second copy of the requested input M.
                    law.reducedQP = @()obj.methodService.nominalQPRepository.paperView( ...
                        obj.methodService.plan.view.referenceBasis);
                end
            elseif strcmp(name, 'P1')
                law.info = @(value, varargin)bmpc_public_p1_info(obj.methodService, value, varargin{:});
            elseif obj.methodSpec.stabilizing
                % Stabilized Method holds the sole runtime reference to its
                % successor-value owner; the public law borrows that handle.
                successorValueService = obj.methodService.successorValueService;
                % The G certificate concerns the successor-value domain
                % (P=Vmatrix, rho=2*Gamma), NOT the F1/U3 local LQR proof.
                law.successorValueCertificate = @()successorValueService.certificate;
                % The localCertificate getter aliases the successor-value certificate.
                law.localCertificate = @()successorValueService.certificate;
                law.lowerValue = @(x)successorValueService.evaluateLowerValue(x(:) - obj.core.target.x(:));
            end
            theory = [];
            law.diagnostics = @diagnose_on_demand;

            function view = diagnose_on_demand(varargin)
                % Return condensed coefficients without computing condition metrics.
                if numel(varargin) == 1 && (ischar(varargin{1}) || ...
                        (isstring(varargin{1}) && isscalar(varargin{1}))) && ...
                        strcmpi(char(varargin{1}), 'core')
                    view = obj.core;
                    return;
                end
                % Compute conditioning diagnostics on demand.
                if isempty(theory)
                    theory = bmpc_theory_diagnostics(obj);
                end
                view = bmpc_public_diagnostics(theory, varargin{:});
            end
        end

        function rec = solveLower(obj, x, theta)
            rec = bmpc_original_lower_public(obj.core, obj.lowerQPService, x, theta, ...
                obj.constraintTolerance);
        end

        function close(obj)
            % Free any prepared numerical resources; repeated close is permitted.
            obj.methodService.close();
        end
    end
    methods (Access = private)
        function result = solveCascadeNominal(obj, mode, isDirectInput, x)
            % Nominal PH/P1/P2/P2M/PC feedback and direct public publication.
            % Only the adapter is flat; physical tracking and independent checks
            % remain in bmpc_nominal_applied_step, with the original lower QP.
            x = x(:);
            feedbackClock = tic;
            %% A. Solve upper plan in the selected decision coordinates.
            plan = obj.methodService.solveFeedbackPlan(x);
            %% B. Apply original constrained tracking (PC alone may bypass).
            r = bmpc_nominal_applied_step(obj.core, obj.lowerQPService, x, ...
                obj.methodSpec, plan, max(2e-5, 20 * obj.constraintTolerance));
            if r.accepted
                % Keep the planned reference, including PH reuse.
                r.referenceTheta = plan.Theta;
            end
            elapsedMs = 1000 * toc(feedbackClock);

            %% C. Enforce bypass and publish the fixed 15-field Result.
            if r.referenceBypass && ~isDirectInput
                error('BMPC:UnapprovedBypass', ...
                    'Only PC may bypass the original lower tracking QP.');
            end
            result = struct('accepted', logical(r.accepted), 'status', r.status, ...
                'u', r.u, 'U', r.appliedU, 'Theta', r.referenceTheta, ...
                'trackingMode', mode, ...
                'referenceBypass', logical(r.referenceBypass) || isDirectInput, ...
                'p2Certified', false, 'cascadeError', r.cascadeError, ...
                'timing_ms', elapsedMs, 'stageCost', r.stageCost, ...
                'currentLowerValue', NaN, ...
                'maxLowerViolation', r.maxLowerViolation, ...
                'maxUpperViolation', r.maxUpperViolation, 'evidence', plan);
        end

    end
end

function result = bmpc_original_lower_public(core, lowerQPService, x, theta, constraintTolerance)
    %BMPC_ORIGINAL_LOWER_PUBLIC Solve the original constrained lower tracking QP.
    x = x(:);
    if isempty(theta)
        theta = kron(ones(core.dimensions.N, 1), core.steady.theta(:));
    end
    theta = theta(:);
    [u, U, ~, info] = bmpc_original_lower_diagnostic(core, lowerQPService, x, theta, constraintTolerance);
    result = bmpc_public_lower_result(U, u, theta, info.solver, info);
end

function result = bmpc_public_lower_result(U, u, theta, solver, evidence)
    %BMPC_PUBLIC_LOWER_RESULT Report the lower optimal input and solver evidence.
    % A rejected lower QP has no applied plant input.
    assert(isstruct(evidence) && isscalar(evidence) && ...
        isfield(evidence, 'accepted') && isscalar(evidence.accepted), ...
        'BMPC:LowerEvidence', 'Original lower QP must supply scalar acceptance evidence.');
    accepted = logical(evidence.accepted);
    result = struct('accepted', accepted, 'status', 'completed', ...
        'u', u, 'U', U, 'Theta', theta, 'solver', solver, 'evidence', evidence);
    if ~accepted
        result.status = 'lower_qp_rejected';
        result.u = [];
        result.U = []; % Never publish an unaccepted input as applied control.
        result.Theta = [];
    end
end

function theta = pick_reference(values)
    if isempty(values)
        theta = [];
    elseif numel(values) == 1
        theta = values{1};
    else
        error('BMPC:LowerReference', 'Use lower(x) or lower(x,theta).');
    end
end

function [mode, isDirectInput] = public_tracking_policy(policy)
    % Name the tracking policy: lower reuse, lower solve, or direct PC input.
    switch policy
        case 'direct-input'
            mode = 'centralized-upper-bypass';
        case 'reuse-lower'
            mode = 'baseline-lower-reuse';
        case 'original-lower'
            mode = 'lower-tracking';
        otherwise
            error('BMPC:TrackingPolicy', 'Unknown prepared tracking policy: %s.', policy);
    end
    isDirectInput = strcmp(policy, 'direct-input');
end

function [delta, details] = bmpc_public_delta(methodService, deltaCertificate, method, x, epsilon, varargin)
    %BMPC_PUBLIC_DELTA Theorem-3 a-posteriori P2 gap bound (full P2 target).
    %   d=P2M.Delta(x)                  solve P2M once and bound its full-P2 gap
    %   d=P2M.Delta_ep(x,epsilon)       J_epsilon near-active bound, epsilon>0
    %   d=P2.Delta(x,blockedPlan)       evaluate a supplied accepted P2M plan
    %   d=P2.Delta(x,U)           evaluate a supplied physical feasible input
    %   [d,details]=...                active indices and dual multipliers
    % Delta and Delta_ep compare a feasible nominal candidate with full P2.
    % They do not bound the Lyapunov-modified stabilizing problem.
    if ~isnumeric(epsilon) || ~isscalar(epsilon) || ~isreal(epsilon) || ...
            ~isfinite(epsilon) || epsilon < 0
        error('BMPC:DeltaEpsilon', ...
            'epsilon must be a finite nonnegative scalar.');
    end
    x = x(:);
    if numel(varargin) > 1
        error('BMPC:DeltaArguments', 'Pass at most one precomputed upper solution.');
    end
    if isempty(varargin)
        % Evaluate the selected nominal upper plan if no candidate is provided.
        plan = methodService.solveUpper(x);
    else
        plan = varargin{1};
    end
    if isnumeric(plan) && isreal(plan) && isvector(plan)
        % A supplied physical U must satisfy all lower and upper inequalities.
        U = plan(:);
    else
        if ~isstruct(plan) || ~isscalar(plan) || ~isfield(plan, 'U') || isempty(plan.U)
            error('BMPC:DeltaCandidate', 'Supply an accepted upper plan or a physical input vector.');
        end
        if ~isfield(plan, 'accepted') || ~isscalar(plan.accepted) || ~logical(plan.accepted)
            error('BMPC:DeltaCandidate', 'The upper candidate must be accepted.');
        end
        U = plan.U(:);
    end
    [delta, details] = deltaCertificate.evaluate(U, x, epsilon);
    if ~isfinite(delta) || ~isreal(delta)
        error('BMPC:DeltaFinite', 'Computed bound is not finite.');
    end
    details.target = 'full-P2';
    details.candidateMethod = method;
    details.value = delta;
end

function view = bmpc_public_diagnostics(report, varargin)
    %BMPC_PUBLIC_DIAGNOSTICS Read the prepared formulation and conditioning data.
    if isempty(varargin)
        section = 'theory';
    elseif numel(varargin) == 1 && (ischar(varargin{1}) || isstring(varargin{1}))
        section = lower(char(varargin{1}));
    else
        error('BMPC:DiagnosticsSection', ...
            'Use diagnostics(), diagnostics(''theory''), diagnostics(''core'') or diagnostics(''conditioning'').');
    end
    switch section
        case 'theory'
            view = report;
        case 'conditioning'
            view = report.Conditioning;
        case 'assumptions'
            view = report.Assumptions;
        case 'steady'
            view = report.Steady;
        case 'core'
            if ~isfield(report, 'Core')
                error('BMPC:DiagnosticsSection', 'Canonical core is not available.');
            end
            view = report.Core;
        otherwise
            error('BMPC:DiagnosticsSection', 'Unsupported diagnostics section: %s.', section);
    end
end

function info = bmpc_public_p1_info(methodService, value, varargin)
    %BMPC_PUBLIC_P1_INFO P1 local SQP convergence and optimality diagnostics.
    %   r=P1.upper(x,phi0); info=P1.info(r);
    %   info=P1.info(x,phi0);
    % A positive exitflag indicates local convergence, not a global P1 optimum.
    if isstruct(value)
        if ~isempty(varargin) || ~isscalar(value) || ~isfield(value, 'info')
            error('BMPC:P1Info', 'Supply a complete P1 upper result.');
        end
        rec = value;
    else
        if numel(varargin) > 1
            error('BMPC:P1Info', 'Supply a state and at most one initial guess.');
        end
        rec = methodService.solveUpper(value, varargin{:});
    end
    info = rec.info;
end

