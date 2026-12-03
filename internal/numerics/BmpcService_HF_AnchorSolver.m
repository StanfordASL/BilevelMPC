classdef BmpcService_HF_AnchorSolver < handle
    %BMPCSERVICE_HF_ANCHORSOLVER Production HF value and anchor service.
    % Only an offline-verified Explicit map is accepted. The original lower QP
    % remains a fallback on map misses, never a second selectable HF backend.
    properties (SetAccess = private)
        model
        explicitMap
        anchorPolicy
    end
    methods
        function obj = BmpcService_HF_AnchorSolver(model, sharedExplicitMap)
            if nargin < 2 || isempty(sharedExplicitMap)
                error('BMPC:HfResources:MapRequired', ...
                    'Production HF requires a prepared, verified Explicit value map.');
            end
            assert(isfield(model.options, 'ExplicitLowerValue') && ...
                model.options.ExplicitLowerValue, ...
                'BMPC:HfResources:MapRequired', ...
                'Production HF requires the configured Explicit value-map mode.');
            obj.model = model;
            verify_prepared_reference_identity(model);
            validate_shared_explicit_map(sharedExplicitMap, model);
            obj.explicitMap = sharedExplicitMap;
            obj.anchorPolicy = BmpcService_HF_AnchorPolicy(model, sharedExplicitMap);
        end

        function a = solveEndpoint(obj, y)
            a = bmpc_value_explicit_witness(obj.model, obj.explicitMap, y);
            if ~a.accepted
                a = bmpc_value_lower_solve(obj.model, y);
            end
        end

        function v = evaluateLowerValue(obj, x)
            % Public lowerValue needs full original physical witness evidence.
            v = bmpc_value_explicit_witness(obj.model, obj.explicitMap, x);
            if ~v.accepted
                v = bmpc_value_lower_bounds(obj.model, x);
            end
        end

        function v = evaluateCurrentValue(obj, x)
            % Current Lyapunov cap uses value-only Explicit; retain original QP fallback.
            v = bmpc_value_explicit_only(obj.model, obj.explicitMap, x);
            if ~v.accepted
                v = bmpc_value_lower_bounds(obj.model, x);
            end
        end

        function a = acquireAnchor(obj, x, p2, cap, capTol)
            a = obj.anchorPolicy.acquireAnchor(x, p2, cap, capTol);
        end
    end
end

function verify_prepared_reference_identity(d)
    H = d.core.lower.H;
    Cx = d.core.lower.Cx;
    TH = d.ThetaGain;
    T = d.T;
    M = d.M;
    eDL = H * d.DL + Cx;
    eTH = d.core.lower.Ctheta * TH - H * T;
    eSpan = TH - M * (M' * TH);
    scaleDL = max(1, norm(Cx, inf));
    scaleTH = max(1, norm(H * T, inf));
    scaleSpan = max(1, norm(TH, inf));
    assert(all(isfinite([eDL(:); eTH(:); eSpan(:)])) && ...
        norm(eDL, inf) <= 1e-9 * scaleDL && ...
        norm(eTH, inf) <= 1e-9 * scaleTH && ...
        norm(eSpan, inf) <= 1e-9 * scaleSpan && ...
        norm(T' * T - eye(size(T, 2)), inf) <= 1e-9 && ...
        norm(M' * M - eye(size(M, 2)), inf) <= 1e-9, ...
        'BMPC:ReferenceTrustSetup', ...
        'Prepared reference identities are inconsistent.');
end

function validate_shared_explicit_map(map, model)
    % Verify that the local value map uses the prepared lower QP.
    % One mandatory preparation boundary, never a per-feedback KKT guard.
    assert(isfield(map, 'offlineKktProof') && ...
        isstruct(map.offlineKktProof) && map.offlineKktProof.Passed, ...
        'BMPC:OfflineKKTProof', ...
        'Explicit hf requires a preparation-verified affine KKT map.');
    assert(isfield(model, 'valueMap') && isstruct(model.valueMap) && ...
        isfield(model.valueMap, 'pieces') && isstruct(map) && ...
        isfield(map, 'pieces') && numel(map.pieces) == numel(model.valueMap.pieces), ...
        'BMPC:HfResources:MapMismatch', ...
        'The supplied hf value map belongs to another lower model.');
    for k = 1:numel(map.pieces)
        prepared = map.pieces(k);
        raw = model.valueMap.pieces(k);
        for name = {'active_idx', 'Aregion', 'bregion', 'Wgain', 'Woffset', ...
                'Qvalue', 'pvalue', 'cvalue'}
            key = name{1};
            assert(isfield(prepared, key) && isfield(raw, key) && ...
                isequaln(prepared.(key), raw.(key)), ...
                'BMPC:HfResources:MapMismatch', ...
                'Shared hf value map differs from the source region.');
        end
    end
end
