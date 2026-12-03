function ms = ToyP1Multistart(nStarts, V2, core, P1, settings)
    %TOYP1MULTISTART P1 solves through the public P1 law.
    % The first initialization is zero, followed by deterministic random references.
    x = settings.InitialState(:);
    NU = core.dimensions.nU;
    ms = empty_multistart(nStarts);

    %% 1. Generate the paper's initial references (deterministic multistart).
    rng(settings.Comparison.randomSeed);
    initialPosition = settings.Comparison.initializationScale * (2 * rand(NU, nStarts) - 1);
    initial = initialPosition / core.steady.Zx(1, 1);
    initial(:, 1) = 0;

    %% 2. Optimize P1 for each reference
    V = NaN(1, nStarts);
    exitflag = NaN(1, nStarts);
    first = NaN(1, nStarts);
    violation = NaN(1, nStarts);
    iterations = NaN(1, nStarts);
    feasible = false(1, nStarts);
    records = cell(1, nStarts);
    feasibilityTolerance = 10 * settings.Solver.ConstraintTolerance;
    for k = 1:nStarts
        try
            record = P1.upper(x, initial(:, k));
            info = P1.info(record); % The same SQP solve, not another optimizer.
            records{k} = record;
            exitflag(k) = info.exitflag;
            first(k) = output_field(info.output, 'firstorderopt');
            violation(k) = output_field(info.output, 'constrviolation');
            iterations(k) = output_field(info.output, 'iterations');
            if ~record.accepted
                continue;
            end
            V(k) = record.f;
            lower = core.lower;
            upper = core.upper;
            feasible(k) = max([0; lower.A * record.U-lower.b0-lower.Bx * x; ...
                upper.A * record.U-upper.b0-upper.Bx * x]) <= feasibilityTolerance;
        catch ME
            % Only a known lower-QP rejection counts as a failed SQP start.
            if ~BilevelMPCIsNumericalRejection(ME)
                rethrow(ME);
            end
        end
    end

    gap = V - V2;
    converged = feasible & isfinite(V) & exitflag > 0;
    globalSuccess = converged & abs(gap) <= settings.Comparison.globalGapTolerance * max(1, abs(V2));
    suboptimal = converged & ~globalSuccess;

    %% 3. Report converged/global/suboptimal runs and their representatives.
    ms.initializationNorm = vecnorm(initial);
    ms.initializationRMS = ms.initializationNorm / sqrt(NU);
    ms.V = V;
    ms.gap = gap;
    ms.exitflag = exitflag;
    ms.feasible = feasible;
    ms.firstOrderOptimality = first;
    ms.constraintViolation = violation;
    ms.iterations = iterations;
    ms.converged = converged;
    ms.globalSuccess = globalSuccess;
    ms.suboptimalConverged = suboptimal;
    ms.solverFailed = ~converged;
    ms.nConverged = sum(converged);
    ms.nGlobal = sum(globalSuccess);
    ms.nSuboptimal = sum(suboptimal);
    ms.nFailed = sum(~converged);
    if any(globalSuccess)
        idx = find(globalSuccess);
        [~, best] = min(V(idx));
        ms.globalPlan = records{idx(best)};
    end
    if any(converged)
        idx = find(converged);
        [~, worst] = max(V(idx));
        ms.worstPlan = records{idx(worst)};
    end

end

function value = output_field(s, name)
    value = NaN;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function ms = empty_multistart(n)
    ms = struct('nStarts', n, 'initializationNorm', [], ...
        'initializationRMS', [], 'V', [], 'gap', [], 'exitflag', [], ...
        'feasible', [], 'firstOrderOptimality', [], ...
        'constraintViolation', [], 'iterations', [], 'converged', [], ...
        'globalSuccess', [], 'suboptimalConverged', [], 'solverFailed', [], ...
        'nConverged', 0, 'nGlobal', 0, 'nSuboptimal', 0, 'nFailed', 0, ...
        'globalPlan', [], 'worstPlan', []);
end
