function linear = bmpc_stage_linear_cost(cost, n, m)
    %BMPC_STAGE_LINEAR_COST Common economic MPC stage-affine cost contract.
    %   ell(x,u,xnext) = 1/2 ||x-xref||_Q^2 + 1/2 ||u-uref||_R^2
    %                     + linear.x'*x + linear.u'*u + linear.xNext'*xnext.
    %   Missing stageLinear means zero coefficients.  This is a COST term,
    %   not a special progress/reward law, and accepts arbitrary dimensions.
    linear = struct('x', zeros(n, 1), 'u', zeros(m, 1), ...
        'xNext', zeros(n, 1));
    if ~isfield(cost, 'stageLinear') || isempty(cost.stageLinear)
        return;
    end
    value = cost.stageLinear;
    assert(isstruct(value) && isscalar(value) && ...
        all(ismember(fieldnames(value), fieldnames(linear))), ...
        'BMPC:StageLinear', 'stageLinear must contain only x/u/xNext.');
    for name = fieldnames(value).'
        key = name{1};
        v = value.(key);
        assert(isnumeric(v) && isreal(v) && ...
            numel(v) == numel(linear.(key)) && all(isfinite(v(:))), ...
            'BMPC:StageLinear', 'Invalid stageLinear.%s.', key);
        linear.(key) = double(v(:));
    end
end
