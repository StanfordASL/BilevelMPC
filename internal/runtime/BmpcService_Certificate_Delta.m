classdef BmpcService_Certificate_Delta < handle
    %BMPCSERVICE_CERTIFICATE_DELTA A posteriori optimality-gap bound to full P2.
    % Delta(U;x) bounds F_U(U;x)-V_2(x) for an upper-feasible input U.
    % Factorization is reused across evaluations for the same control law.
    properties (Access = private)
        core
        gapFactors = []
    end
    methods
        function obj = BmpcService_Certificate_Delta(core)
            obj.core = core;
        end

        function [delta, details] = evaluate(obj, U, x, epsilon)
            % The comparison space is full P2, even for a blocked candidate.
            if isempty(obj.gapFactors)
                lower = obj.core.lower;
                upper = obj.core.upper;
                obj.gapFactors = bmpc_prepare_gap_certificate(upper.H, [lower.A; upper.A]);
            end
            [delta, details] = bmpc_canonical_delta( ...
                obj.core, U, x, epsilon, obj.gapFactors);
        end
    end
end
