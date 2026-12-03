classdef BmpcService_QP_OriginalLower < handle
    %BMPCSERVICE_QP_ORIGINALLOWER One physical lower tracking-QP service for every runtime.
    % Data source: BilevelMPC.m canonical condensed core, never a witness or
    % stationarity snapshot.  Named L1 functions handle the numerical inequality QP,
    % original-coordinate KKT audit and positive definite analytic shortcut.
    properties (SetAccess = private)
        core
        options
        cache
    end
    methods
        function obj = BmpcService_QP_OriginalLower(canonical, options, preparedCache)
            % Internal service: the caller already validated the canonical core
            % once, immediately after condensation in BilevelMPC.m.
            % Retain original-QP primal/KKT acceptance in the prepared solver.
            if nargin < 2
                options = struct();
            end
            assert(isstruct(options) && isscalar(options), ...
                'BMPC:LowerOptions', 'Lower QP options must be a scalar struct.');
            defaults = struct('LinearTolerance', 1e-8, 'KKTTolerance', 1e-7);
            names = fieldnames(defaults);
            for k = 1:numel(names)
                if isfield(options, names{k})
                    defaults.(names{k}) = options.(names{k});
                end
            end
            assert(isscalar(defaults.LinearTolerance) && isfinite(defaults.LinearTolerance) && ...
                defaults.LinearTolerance > 0 && isscalar(defaults.KKTTolerance) && ...
                isfinite(defaults.KKTTolerance) && defaults.KKTTolerance > 0, ...
                'BMPC:LowerOptions', 'Lower KKT tolerances must be positive.');
            obj.options = defaults;
            obj.core = canonical;
            % Prepared inequality QP: original physical H_L and G_L matrices.
            H = canonical.lower.H;
            A = canonical.lower.A;
            if nargin >= 3
                % Trusted internal caller: same canonical QP, independent solver
                % acceptance tolerances. Do not repeat the fixed factorization.
                obj.cache = preparedCache;
            else
                obj.cache = bmpc_prepare_dense_qp(H, A, H, 'active-set');
            end
        end

        function a = solve(obj, x, theta, override)
            % theta=[] means the zero reference for a modified lower value.
            % Stationarity PH supplies its own physical steady reference.
            d = obj.core.dimensions;
            n = d.n;
            q = d.nU;
            x = x(:);
            assert(isnumeric(x) && isreal(x) && numel(x) == n && all(isfinite(x)), ...
                'BMPC:LowerState', 'Expected a finite physical state.');
            if nargin < 3 || isempty(theta)
                theta = zeros(q, 1);
            end
            theta = theta(:);
            assert(isnumeric(theta) && isreal(theta) && numel(theta) == q && all(isfinite(theta)), ...
                'BMPC:LowerReference', 'Expected a finite full stacked reference.');
            L = obj.core.lower;
            % Complete original cost: f_0 is retained, even if zero in both
            % paper examples. Do not independently re-assemble the QP.
            f = L.Cx * x + L.f0 - L.Ctheta * theta;
            b = L.b0 + L.Bx * x;
            solveOptions = obj.options;
            if nargin >= 4 && ~isempty(override)
                % A Witness proof can request its own KKT thresholds while
                % borrowing the very same lower-QP factorization/service.
                assert(isstruct(override) && isscalar(override), ...
                    'BMPC:LowerOptions', 'Per-call numerical policy must be a scalar struct.');
                for key = {'LinearTolerance', 'KKTTolerance'}
                    name = key{1};
                    if isfield(override, name)
                        solveOptions.(name) = override.(name);
                    end
                end
                assert(isscalar(solveOptions.LinearTolerance) && ...
                    isfinite(solveOptions.LinearTolerance) && solveOptions.LinearTolerance > 0 && ...
                    isscalar(solveOptions.KKTTolerance) && ...
                    isfinite(solveOptions.KKTTolerance) && solveOptions.KKTTolerance > 0, ...
                    'BMPC:LowerOptions', 'Per-call lower KKT tolerances must be positive.');
            end
            % External prepared QP solver validates physical primal/KKT residuals.
            a = bmpc_dense_qp(obj.cache, f, b, solveOptions);
            if ~a.numericCall
                a.source = 'analytic_unconstrained';
            else
                a.source = 'quadprog';
            end
        end
    end
end
