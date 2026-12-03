function t = BmpcDesignTerminal(model, lower, options)
    %BMPCDESIGNTERMINAL Construct a stabilizing terminal cost and constraint set.
    %   t=BmpcDesignTerminal(model,lower[,options])
    %   lower.terminalDesign.method:
    %     'dare-invariant-polytope': DARE + an invariant inner polytope
    %          induced by lower stage inequalities, input bounds and terminalSeed.
    %     'dare-given-polytope': DARE cost + explicitly provided terminal rows.
    %          The supplied terminal rows are NOT automatically an invariant set.
    %   Terminal weights are computed by DARE. Invariant sets are checked by LP.
    if nargin < 3 || isempty(options)
        options = struct();
    end

    %% A. Terminal DARE: P, K, and Schur-stable Acl = A - B*K.
    % External dare() provides the terminal quadratic and feedback gain.
    method = char(lower.terminalDesign.method);
    xs = zeros(size(model.A, 1), 1);
    us = zeros(size(model.B, 2), 1);
    if isfield(options, 'EquilibriumState')
        xs = double(options.EquilibriumState(:));
    end
    if isfield(options, 'EquilibriumInput')
        us = double(options.EquilibriumInput(:));
    end
    A = double(model.A);
    B = double(model.B);
    Q = double(lower.cost.Q);
    R = double(lower.cost.R);
    [P, ~, K] = dare(A, B, Q, R);
    P = (P + P') / 2;
    Acl = A - B * K;
    assert(max(abs(eig(Acl))) < 1, 'BMPC:TerminalSchur', ...
        'The DARE feedback is not Schur stable.');
    err = P - Acl' * P * Acl - Q - K' * R * K;
    assert(norm(err, 'fro') / max(1, norm(P, 'fro')) < 1e-8, ...
        'BMPC:TerminalDARE', 'DARE decrease identity failed.');
    t = struct('P', P, 'K', K, 'Acl', Acl, 'Hf', [], 'hf', [], ...
        'method', method, 'TerminalProvenance', '', ...
        'TerminalPreimageHistory', [], ...
        'TerminalMaxExcess', NaN, 'TerminalVerificationExcess', NaN, ...
        'DAREResidual', norm(err, 'fro'), 'DARERelativeResidual', norm(err, 'fro') / max(1, norm(P, 'fro')), ...
        'EquilibriumState', xs, 'EquilibriumInput', us);

    %% B. Terminal inequalities: invariant DARE set or prescribed Hf*x <= hf.
    switch method
        case 'dare-invariant-polytope'
            con = lower.constraints;
            % Combine input limits, stage state bounds, and terminal-set seed.
            st = con.stage;
            bo = con.bounds;
            seed = con.terminalSeed;
            Hs = double(st.Cx);
            hs = double(st.c(:));
            Hseed = [Hs; double(seed.A)];
            hseed = [hs; double(seed.b(:))];
            lowerInput = double(con.bounds.uMin(:));
            upperInput = double(con.bounds.uMax(:));
            [Hf, history, maxExcess] = invariant_polytope( ...
                Hseed, hseed - Hseed * xs, K, lowerInput - us, upperInput - us, Acl);
            t.Hf = Hf;
            t.hf = ones(size(Hf, 1), 1) + Hf * xs;
            t.TerminalProvenance = 'physical_constraints_DARE';
            t.TerminalPreimageHistory = history;
            t.TerminalMaxExcess = maxExcess;
            if isfield(options, 'VerifyTerminal') && options.VerifyTerminal
                t.TerminalVerificationExcess = verify_polytope( ...
                    Hf, Acl, Hs, hs - Hs * xs, K, lowerInput - us, upperInput - us);
            end
        case 'dare-given-polytope'
            assert(~isfield(options, 'VerifyTerminal') || ~options.VerifyTerminal, ...
                'BMPC:TerminalVerificationUnavailable', ...
                'A fixed terminal set is not certified invariant by this policy.');
            fixed = lower.constraints.terminal;
            t.Hf = double(fixed.A);
            t.hf = double(fixed.b(:));
            t.TerminalProvenance = 'given_terminal_DARE_cost_no_invariance_claim';
        otherwise
            error('BMPC:TerminalPolicy', 'Unsupported terminal design policy %s.', method);
    end
end

function excess = verify_polytope(Hf, Acl, Hs, hs, K, umin, umax)
    % Check terminal-set invariance: max_x (a_i*x - b_i) <= 0 by LP.
    % External linprog() checks the preimage and physical admissibility rows.
    if exist('linprog', 'file') == 0
        error('BMPC:TerminalLinprog', 'Optimization Toolbox linprog is required.');
    end
    Acheck = [Hf * Acl; Hs; -K; K];
    bcheck = [ones(size(Hf, 1), 1); hs(:); umax(:); -umin(:)];
    opt = optimoptions('linprog', 'Display', 'none');
    excess = -inf;
    for j = 1:size(Acheck, 1)
        [~, fval, flag] = linprog(-Acheck(j, :)', Hf, ones(size(Hf, 1), 1), ...
            [], [], [], [], opt);
        if flag ~= 1 || ~isfinite(fval)
            error('BMPC:TerminalVerifyLP', ...
                'LP failed on row %d (exitflag %d).', j, flag);
        end
        excess = max(excess, -fval - bcheck(j));
    end
    if excess > 3e-7
        error('BMPC:TerminalInvariant', ...
            'New DARE terminal set not invariant/admissible (max excess %.3e).', excess);
    end
end

function [Hf, history, maxExcess] = invariant_polytope(Hs, hs, K, umin, umax, Acl)
    %INVARIANT_POLYTOPE Construct the invariant set from physical preimages.
    % External linprog() removes violated/admissible preimage inequalities.
    % Start from ALL physical stage state limits and DARE-feedback input limits
    %   X0 = {x: Hs*x<=hs, umin<=-K*x<=umax}.
    % Iteratively intersect with the backwards preimages of X0 under Acl.
    % Remove LP-redundant inequalities and verify positive invariance by LP.
    % Requires Optimization Toolbox linprog.
    Hs = double(Hs);
    hs = double(hs(:));
    K = double(K);
    umin = double(umin(:));
    umax = double(umax(:));
    Acl = double(Acl);
    n = size(Acl, 1);
    assert(all(hs > 0) && all(umax > 0) && all(umin < 0), ...
        'BMPC:TerminalInput', 'Inconsistent physical bounds.');
    H0 = [Hs; -K; K];
    b0 = [hs; umax; -umin];
    H = H0;
    b = b0;
    C = H0;
    LP = optimoptions('linprog', 'Display', 'none');
    history = zeros(80, 4);
    converged = false;
    for k = 1:80
        C = C * Acl;
        added = 0;
        maxExcess = 0;
        for i = 1:size(C, 1)
            [~, obj, flag] = linprog(-C(i, :)', H, b, [], [], [], [], LP);
            if flag <= 0 || ~isfinite(obj)
                error('BMPC:TerminalLP', ...
                    'Preimage LP failed on iteration %d, row %d (exitflag %d).', k, i, flag);
            end
            excess = -obj - b0(i);
            maxExcess = max(maxExcess, excess);
            if excess > 1e-8
                H = [H; C(i, :)];
                b = [b; b0(i)]; %#ok<AGROW>
                added = added + 1;
            end
        end
        history(k, :) = [k, added, size(H, 1), maxExcess];
        if added == 0
            history = history(1:k, :);
            converged = true;
            break;
        end
    end
    assert(converged, 'BMPC:TerminalConvergence', ...
        'Preimages did not converge within 80 iterations.');
    % Remove redundant rows. Test every row against all the other rows.
    for i = size(H, 1):-1:1
        keep = true(size(H, 1), 1);
        keep(i) = false;
        [~, obj, flag] = linprog(-H(i, :)', H(keep, :), b(keep), [], [], [], [], LP);
        if flag > 0 && isfinite(obj) && -obj <= b(i) + 1e-8
            H = H(keep, :);
            b = b(keep);
        end
    end
    % Normalize in deviation coordinates: Hf*(x-xs)<=1; translate the RHS at the caller.
    Hf = bsxfun(@rdivide, H, b);
    assert(all(isfinite(Hf(:))) && size(Hf, 2) == n, ...
        'BMPC:TerminalNormalize', 'Nonfinite terminal rows.');
    Averify = [Hf * Acl; Hs; -K; K];
    bverify = [ones(size(Hf, 1), 1); hs; umax; -umin];
    maxExcess = -inf;
    for j = 1:size(Averify, 1)
        [~, obj, flag] = linprog(-Averify(j, :)', Hf, ...
            ones(size(Hf, 1), 1), [], [], [], [], LP);
        if flag <= 0 || ~isfinite(obj)
            error('BMPC:TerminalVerifyLP', ...
                'Verification LP failed on row %d (exitflag %d).', j, flag);
        end
        maxExcess = max(maxExcess, -obj - bverify(j));
    end
    assert(maxExcess <= 3e-7, ...
        'BMPC:TerminalInvariant', ...
        'New terminal set is not invariant/admissible: %.3g.', maxExcess);
end
