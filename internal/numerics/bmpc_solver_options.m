function o = bmpc_solver_options(user)
    %BMPC_SOLVER_OPTIONS Numerical/certificate options without example or I/O data.
    % Called during setup only. Quadrotor supplies experiment options separately.
    if nargin < 1
        user = struct();
    end
    o = struct('Alpha', 0.95, 'AnchorMethod', 'quadprog', ...
        'AnalyticAnchor', true, 'AnalyticAnchorMaxNorm', 1e-6, 'TryUnconstrainedAnchor', false, ...
        'EllipsoidMaxIterations', 1500, ...
        'FastTracking', false, 'ExplicitLowerValue', false, ...
        'ValueMapTolerance', 1e-8, 'LinearTolerance', 1e-8, 'KKTTolerance', 1e-7, ...
        'CapAbsoluteTolerance', 1e-24, 'CapRelativeTolerance', 2e-8);
    assert(isstruct(user) && isscalar(user), 'BMPC:Options', 'Options must be a scalar struct.');
    names = fieldnames(user);
    for k = 1:numel(names)
        assert(isfield(o, names{k}), 'BMPC:Options', 'Unknown solver option: %s', names{k});
        o.(names{k}) = user.(names{k});
    end
    validateattributes(o.Alpha, {'double'}, {'scalar', '>', 0, '<', 1});
    assert(any(strcmp(char(o.AnchorMethod), {'analytic', 'ellipsoid', 'quadprog'})), ...
        'BMPC:Options', 'AnchorMethod must be analytic, ellipsoid, or quadprog.');
    validateattributes(o.EllipsoidMaxIterations, {'numeric'}, {'scalar', 'integer', '>=', 1, '<=', 10000000});
    validateattributes(o.AnalyticAnchor, {'logical', 'double'}, {'scalar', 'binary'});
    validateattributes(o.TryUnconstrainedAnchor, {'logical', 'double'}, {'scalar', 'binary'});
    validateattributes(o.FastTracking, {'logical', 'double'}, {'scalar', 'binary'});
    validateattributes(o.ExplicitLowerValue, {'logical', 'double'}, {'scalar', 'binary'});
    validateattributes(o.AnalyticAnchorMaxNorm, {'double'}, {'scalar', 'real', 'nonnegative', 'finite'});
end
