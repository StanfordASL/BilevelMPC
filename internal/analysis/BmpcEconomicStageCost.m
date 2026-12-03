function stage = BmpcEconomicStageCost(cost, x, v, xnext, xs, us)
    %BMPCECONOMICSTAGECOST Common physical stage cost, relative to equilibrium.
    %  0.5*||x-xt||_Q^2 + 0.5*||v-ut||_R^2
    %     + stageLinear.x'*x + stageLinear.u'*v + stageLinear.xNext'*xnext
    %  minus the SAME expression at the declared steady pair (xs,us).
    %  Config preparation validates the dimensions and normalized stageLinear.
    x = x(:);
    v = v(:);
    xnext = xnext(:);
    xs = xs(:);
    us = us(:);
    Q = cost.Q;
    R = cost.R;
    xt = cost.referenceState(:);
    ut = cost.referenceInput(:);
    a = cost.stageLinear;
    stage = 0.5 * (x - xt)' * Q * (x - xt) + 0.5 * (v - ut)' * R * (v - ut) ...
        +a.x' * x + a.u' * v + a.xNext' * xnext ...
        -0.5 * (xs - xt)' * Q * (xs - xt) - 0.5 * (us - ut)' * R * (us - ut) ...
        -(a.x + a.xNext)' * xs - a.u' * us;
end
