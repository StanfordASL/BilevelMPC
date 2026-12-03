function result = BilevelMPCReproduce(mode)
    %BILEVELMPCREPRODUCE Check the environment or reproduce the paper studies.
    %   BilevelMPCReproduce('diagnose')       % toolboxes, paths and MEX presence
    %   BilevelMPCReproduce('paper')          % Toy and Quadrotor experiments
    %   BilevelMPCReproduce('paper-fresh-m')  % recompute Quadrotor M by greedy design
    if nargin < 1 || isempty(mode)
        mode = 'diagnose';
    end
    assert((ischar(mode) || (isstring(mode) && isscalar(mode))), ...
        'BMPC:ReleaseMode', 'Specify diagnose, paper or paper-fresh-m.');
    mode = lower(char(mode));
    assert(any(strcmp(mode, {'diagnose', 'paper', 'paper-fresh-m'})), ...
        'BMPC:ReleaseMode', 'Unknown reproduction mode: %s.', mode);
    setup_BilevelMPC();
    status = BilevelMPCEnvironment();
    result = struct('Mode', mode, 'Environment', status);
    if strcmp(mode, 'diagnose')
        return;
    end
    assert(status.Ready, 'BMPC:ReleaseDependencies', ...
        'Required toolbox functions or the active project path are missing.');
    originalVisible = get(groot, 'DefaultFigureVisible');
    restoreVisible = onCleanup(@()set(groot, 'DefaultFigureVisible', originalVisible)); %#ok<NASGU>
    set(groot, 'DefaultFigureVisible', 'on');
    result.Toy = ToyExperiment();
    clear restoreVisible; % Restore the caller's figure default for Quadrotor.
    if strcmp(mode, 'paper-fresh-m')
        result.Quadrotor = QuadrotorExperiment('regenerate-m');
    else
        result.Quadrotor = QuadrotorExperiment();
    end
    fprintf('[BilevelMPC reproduction] %s completed.\n', mode);
end
