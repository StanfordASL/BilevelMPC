classdef BmpcService_Method_P2hf < BmpcService_Method_StabilizedBase
    %BMPCSERVICE_METHOD_P2HF Construct a feasible P2^M successor-value step.
    % Certify the nominal solution or interpolate it with a Lyapunov-feasible anchor.
    methods
        function obj = BmpcService_Method_P2hf(core, valueService, methodSpec)
            if ~methodSpec.feasible || methodSpec.exact
                error('BMPC:StabilizedMethod', 'P2hf requires the feasible MethodSpec.');
            end
            obj@BmpcService_Method_StabilizedBase( ...
                core, valueService, methodSpec);
        end
    end
    methods (Static)
        function [selected, anchorSolver] = prepareResources(core, selected, offline)
            % Construct a local V_L map from deterministic, feasible seed states.
            % Prepare the anchor solver for cases where nominal P2^M fails the cap.
            % The anchor and value map use the same fixed-reference lower QP.
            assert(isstruct(selected) && isfield(selected, 'lowerService') && ...
                isa(selected.lowerService, 'BmpcService_QP_OriginalLower'), ...
                'BMPC:HfResources:Lower', 'hf assets require one selected canonical lower-QP model.');
            fprintf('[ValueMap] Building local lower-value regions from deterministic offline seeds.\n');
            seeds = bmpc_hf_offline_seed_states(selected, offline.steps);
            [rawValueMap, ~] = bmpc_build_explicit_value_map(core, ...
                struct('MaxSeedQPs', offline.maxSeedQPs, ...
                'SeedStates', seeds, 'Equilibrium', core.steady.x(:)));
            % The lower-value map is part of the prepared successor model.
            selected.valueMap = rawValueMap;
            preparedValueMap = bmpc_prepare_explicit_value_map(selected);
            anchorSolver = BmpcService_HF_AnchorSolver(selected, preparedValueMap);
        end
    end
    methods (Access = protected)
        function result = solveDeviation(obj, e)
            % Borrow the prepared HF solver from its sole lifetime owner.
            solver = obj.successorValueService.feasibleAnchor();
            result = bmpc_hf_step(obj.successorValueService.model, solver, e);
        end
    end
end
