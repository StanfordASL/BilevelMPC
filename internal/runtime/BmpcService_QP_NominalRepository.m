classdef BmpcService_QP_NominalRepository < handle
    %BMPCSERVICE_QP_NOMINALREPOSITORY Prepared QPs for reduced and centralized MPC.
    % P2^M optimizes Xi with Theta=M*Xi; PC optimizes physical U.
    properties (Access = private)
        core
        options
        createView
        centralPrepared = []
        reducedQPPlans = {}
    end
    properties (Constant, Access = private)
        maxReducedPlans = 16
    end
    methods
        function obj = BmpcService_QP_NominalRepository(core, options, createView)
            assert(strcmp(core.coordinateFrame, 'physical'), 'BMPC:NominalRepository', ...
                'Nominal plans must be constructed from the physical canonical core.');
            obj.core = core;
            obj.options = options;
            % Condensed QP coefficients come from BilevelMPC.m.
            obj.createView = createView;
        end

        function plan = reduced(obj, M)
            % The plan itself owns the reference basis; avoid parallel caches.
            for ii = 1:numel(obj.reducedQPPlans)
                cachedPlan = obj.reducedQPPlans{ii};
                if isequal(M, cachedPlan.view.referenceBasis)
                    plan = cachedPlan;
                    return;
                end
            end
            NU = obj.core.dimensions.nU;
            M = validate_M(M, NU);
            % Reference coordinates: Theta=M*Xi and H_L*T_M=C_Theta*M.
            % This multiplication order is used consistently for every rank.
            T_M = obj.core.lower.H \ (obj.core.lower.Ctheta * M);
            view = obj.createView(obj.core, T_M, obj.core.stationarity.D, 'stationarity-reduced');
            view.decisionCoordinates = 'reference';
            view.referenceBasis = M;
            plan = BmpcService_QP_NominalPlan.prepare(view, obj.options);
            % Evict older prepared bases when the cache is full.
            if numel(obj.reducedQPPlans) >= obj.maxReducedPlans
                obj.reducedQPPlans(1) = [];
            end
            obj.reducedQPPlans{end + 1} = plan;
        end

        function plan = central(obj)
            if ~isempty(obj.centralPrepared)
                plan = obj.centralPrepared;
                return;
            end
            NU = obj.core.dimensions.nU;
            view = obj.createView(obj.core, eye(NU), zeros(NU, obj.core.dimensions.n), 'centralized-physical-input');
            view.decisionCoordinates = 'physical-input';
            plan = BmpcService_QP_NominalPlan.prepare(view, obj.options);
            obj.centralPrepared = plan;
        end

        function view = inputSubspaceView(obj, T)
            NU = obj.core.dimensions.nU;
            assert(isnumeric(T) && isreal(T) && size(T, 1) == NU && ~isempty(T) && ...
                size(T, 2) <= NU && all(isfinite(T(:))) && rank(T) == size(T, 2), ...
                'BMPC:OfflineInputSubspace', 'Expected a finite full-column-rank physical-input basis.');
            view = obj.createView(obj.core, T, obj.core.stationarity.D, 'offline-input-subspace');
            view.decisionCoordinates = 'physical-input-subspace';
        end

        function view = paperView(obj, M)
            % Export the affine QP representation solved by P2^M.
            if nargin < 2 || isempty(M)
                M = eye(obj.core.dimensions.nU);
            end
            plan = obj.reduced(M);
            view = plan.view;
        end

    end
end

function M = validate_M(M, nRows)
    if ~isnumeric(M) || ~isreal(M) || any(~isfinite(M(:))) || ...
            size(M, 1) ~= nRows || isempty(M) || rank(M) ~= size(M, 2)
        error('BilevelMPC:InvalidBlockingMatrix', ...
            'A blocking matrix must be numeric, have NU rows, and full column rank.');
    end
end
