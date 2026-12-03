function result = ToyComparison(core, laws, problem, settings)
    %TOYCOMPARISON P1 multistart and P2/PC equivalence

    %% 1. Solve PH, P1, P2 and PC
    NU = core.dimensions.nU;
    x0 = settings.InitialState(:);
    S = struct( 'PH',       laws.PH.upper(x0), ...
                'P1zero',   laws.P1.upper(x0, zeros(NU, 1)), ...
                'P2',       laws.P2.upper(x0), ...
                'PC',       laws.PC.upper(x0));
    V2 = S.P2.f;

    %% 2. Multistart SQP for P1
    nMultistart = settings.P1Multistarts;
    ms = ToyP1Multistart(nMultistart, V2, core, laws.P1, settings);

    fprintf('[P1 multistart]\n');
    fprintf('* converged/global/suboptimal/failed = %d/%d/%d/%d\n', ms.nConverged, ms.nGlobal, ms.nSuboptimal, ms.nFailed);
    status  = repmat({'solver-failed'}, nMultistart, 1);
    status(ms.suboptimalConverged(:)) = repmat({'suboptimal-converged'}, ms.nSuboptimal, 1);
    status(ms.globalSuccess(:)) = repmat({'global-converged'}, ms.nGlobal, 1);
    multistartTable = table((1:nMultistart)', ...
        ms.initializationNorm(:), ms.initializationRMS(:), ms.V(:), ms.gap(:), ...
        ms.exitflag(:), ms.feasible(:), ms.converged(:), ms.globalSuccess(:), ms.suboptimalConverged(:), ...
        ms.solverFailed(:), ms.firstOrderOptimality(:), ms.constraintViolation(:), ms.iterations(:), status, ...
        'VariableNames', {'Run', 'InitializationNorm', 'InitializationRMS', ...
        'V1', 'GapToV2', 'Exitflag', 'Feasible', 'Converged', 'GlobalSolution', ...
        'SuboptimalConverged', 'SolverFailed', 'FirstOrderOptimality', 'ConstraintViolation', 'Iterations', 'Status'});
    writetable(multistartTable, fullfile(settings.OutputDir, 'comparison_multistart.csv'));

    %% 3. Select converged P1 trajectories for display
    globalP1 = ms.globalPlan;
    subP1 = ms.worstPlan;

    %% 4. Compute P2=PC equivalence and P1 global/local gaps
    equivalenceError = norm(S.P2.U - S.PC.U, inf);
    globalGap = globalP1.f - V2;
    representativeSuboptimalGap = subP1.f - V2;

    %% 5. Plot
    result = struct;
    result.solutions = S;
    result.multistart = ms;
    result.globalP1 = globalP1;
    result.representativeSuboptimalP1 = subP1;
    result.equivalenceError = equivalenceError;
    result.globalGap = globalGap;
    result.representativeSuboptimalGap = representativeSuboptimalGap;

    result.figure = bmpc_plot_paper_toy_comparison(result, core, problem, settings);

end
