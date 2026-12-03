function [M, info] = BmpcReferenceBlocking(core, kind, spec)
    %BMPCREFERENCEBLOCKING Common reference-space constructions for N-step MPC.
    %  M=BmpcReferenceBlocking(core,'selected_normals',struct('Rows',rows))
    %  M=BmpcReferenceBlocking(core,'uniform',struct('Blocks',nBlocks))
    %  M=BmpcReferenceBlocking(core,'prefix_tail',struct('Rank',r))
    %  M=BmpcReferenceBlocking(core,'explicit',struct('M',inputM))
    %  This constructs a REFERENCE basis, not an input-control law.
    %  The selected-normal formula realizes Proposition 2:
    %     im M = im [1_N kron I_m, Ctheta^{-1} * GL(I,:)'].
    %  M must have full column rank; im M contains the selected directions.
    N = double(core.dimensions.N);
    m = double(core.dimensions.m);
    info = struct('ProjectorError', NaN);
    switch char(kind)
        case 'uniform'
            nBlocks = spec.Blocks;
            validateattributes(nBlocks, {'numeric'}, {'scalar', 'integer', 'positive'});
            assert(mod(N, nBlocks) == 0, 'BMPC:BlockingBlocks', 'Number of blocks must divide the horizon N.');
            Lblock = N / nBlocks;
            blockIndicators = kron(eye(nBlocks), ones(Lblock, 1) / sqrt(Lblock));
            M = kron(blockIndicators, eye(m));
        case 'prefix_tail'
            % The first r-1 reference stages are independent; the remaining
            % stages share one reference. r=N recovers the full input space.
            r = spec.Rank;
            validateattributes(r, {'numeric'}, {'scalar', 'integer', '>=', 1, '<=', N});
            B = zeros(N, r);
            index = [1:r, r * ones(1, N-r)];
            for k = 1:N
                B(k, index(k)) = 1;
            end
            M = kron(B, eye(m));
        case 'explicit'
            M = double(spec.M);
            assert(isnumeric(spec.M) && isreal(spec.M) && ismatrix(M) && size(M, 1) == N * m && ...
                ~isempty(M) && size(M, 2) <= N * m && all(isfinite(M(:))) && rank(M) == size(M, 2), ...
                'BMPC:BlockingExplicit', 'Explicit M must have independent columns; steady directions are optional.');
        case 'selected_normals'
            rows = double(spec.Rows(:).');
            assert(numel(unique(rows)) == numel(rows) && all(rows >= 1) && all(rows <= size(core.lower.A, 1)), ...
                'BMPC:BlockingRows', 'Selected normals must be distinct valid lower constraint rows.');
            Msteady = kron(ones(N, 1), eye(m));
            Gnormal = double(core.lower.A(rows, :)).';
            assert(rcond(core.lower.Ctheta) > 1e-11, 'BMPC:BlockingCoupling', 'Full Ctheta is too ill-conditioned for selected-normal MB.');
            M = orth([Msteady, core.lower.Ctheta \ Gnormal]);
            assert(size(M, 2) == m + numel(rows), 'BMPC:BlockingRank', 'Selected normals must increase the reference rank.');
            Tconstructed = orth(core.lower.H \ (core.lower.Ctheta * M));
            Ttarget = orth([core.lower.H \ (core.lower.Ctheta * Msteady), core.lower.H \ Gnormal]);
            err = norm(Tconstructed * Tconstructed.' - Ttarget * Ttarget.', 'fro');
            assert(err < 1e-7, 'BMPC:BlockingSpan', 'Selected-normal input subspaces disagree: %.3g.', err);
            info.ProjectorError = err;
        otherwise
            error('BMPC:BlockingKind', 'Unknown reference blocking kind %s.', char(kind));
    end
end
