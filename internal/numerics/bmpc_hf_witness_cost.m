function [J, Y] = bmpc_hf_witness_cost(d, W, y0)
    %BMPC_HF_WITNESS_COST Physical lower rollout through the production MEX.
    % The MEX is checked/built once during feasible-HF preparation.
    core = d.core;
    [J, Y] = bmpc_witness_rollout_mex(core.plant.A, core.plant.B, ...
        core.lower.Q, core.lower.R, core.terminal.P, W, y0, core.dimensions.N);
end
