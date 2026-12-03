function a = bmpc_anchor_candidate(a)
    %BMPC_ANCHOR_CANDIDATE Record a feasible Lyapunov anchor candidate.
    % MEX feasibility does not imply joint-QP optimality; the caller verifies
    % the original inequalities, witness value, and contraction cap.
    required = {'U', 'W', 'value', 'source', 'optimal', 'kkt', 'dynamicsResidual'};
    assert(isstruct(a) && isscalar(a) && all(isfield(a, required)) && ...
        isstruct(a.kkt) && isscalar(a.kkt) && isfield(a.kkt, 'primal'), ...
        'BMPC:AnchorContract', 'Anchor must return the common numerical evidence.');
    assert((islogical(a.optimal) || isnumeric(a.optimal)) && isscalar(a.optimal) && ...
        any(a.optimal == [0 1]), 'BMPC:AnchorContract', ...
        'Anchor optimality must be a scalar logical flag.');
    if ~isfield(a, 'feasibilityCertified')
        % Mark optimality only when the original primal and KKT checks pass.
        a.feasibilityCertified = logical(a.optimal);
    end
    assert((islogical(a.feasibilityCertified) || isnumeric(a.feasibilityCertified)) && ...
        isscalar(a.feasibilityCertified) && any(a.feasibilityCertified == [0 1]), ...
        'BMPC:AnchorContract', 'Anchor feasibility must be a scalar logical flag.');
    a.optimal = logical(a.optimal);
    a.feasibilityCertified = logical(a.feasibilityCertified);
end
