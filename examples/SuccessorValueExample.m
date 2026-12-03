% SUCCESSORVALUEEXAMPLE Minimal P2hM: exact Lyapunov QCQP via fmincon SQP.
% No explicit value map is required; native kernels are built during preparation.
% Run from the package root: run(fullfile('examples','SuccessorValueExample.m')).
exampleRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(exampleRoot);
setup_BilevelMPC();
problem = struct('N', 3, 'SampleTime', .3, 'model', struct('A', .8, 'B', .3));
problem.lower.cost = struct('Q', 1, 'R', 1, 'Q0', 1);
problem.lower.terminalDesign = struct('method', 'dare-invariant-polytope');
problem.lower.constraints = struct('bounds', struct('uMin', -1, 'uMax', 1), ...
    'stage', struct('Cx', [1; -1], 'c', [2; 2], 'stateTime', 'next'), 'terminalSeed', struct('A', [1; -1], 'b', [1; 1]));
problem.upper.cost = struct('Q', 1, 'R', 1, 'P', 0, 'Q0', 1);
problem.upper.constraints.stage = struct('Cx', [1; -1], 'c', [2; 2], 'stateTime', 'next');
request = struct('M', ones(3, 1) / sqrt(3), ...
    'Alpha', .95, 'Gamma', .01, ...
    'preparation', struct('Offline', struct('BuildValueMap', false, 'MaxSeedQPs', 0)));
law = BilevelMPC(problem, 'P2hM', request);
cleanup = onCleanup(@()law.close());
x = .1;
applied = law.cascade(x);
assert(applied.accepted, 'Example:Rejected', 'No certified input returned; inspect applied.status.');
u = applied.u;
xnext = problem.model.A * x + problem.model.B * u;
theory = law.diagnostics('theory');
disp(struct('x', x, 'u', u, 'xnext', xnext, 'status', applied.status));
disp(theory.Certificates);
clear cleanup law;
