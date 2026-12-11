%  Script to test KroneckerSumSolver and the solvers it calls

addpath('../src')

n = 4;  % must be >= 4
A = randn(n,n) - 3*eye(n);              % stable, so the system is nonsingular

for d=2:4
  b = randn(n^d,1);
  xRef = KroneckerSumSolverDense(A,b,d);

  solvers = {'dense','bartels-stewart','spectral','BartelsStewart'};
  if ( exist('lyapunov_recursive','file') || exist('laplace_recursive','file') )
    solvers{end+1} = 'tensor-recursive';
  end
  for i=1:length(solvers)
    x = KroneckerSumSolver(A,b,d,solvers{i});
    err = norm(x-xRef)/norm(xRef);
    assert( err<1e-10, sprintf('%s failed at d=%d (error %g)',solvers{i},d,err) )
  end

  % the residual of the reference solution
  assert( norm(LyapProduct(A,xRef,d)-b)<1e-10*norm(b) )
end

% the default choice is spectral
[~,solver] = KroneckerSumSolver(A,randn(n^3,1),3);
assert( strcmp(solver,'spectral') )

% a defective (Jordan block) matrix: spectral falls back to bartels-stewart
J = -eye(n);
J(1:4,1:4) = [-1 1 0 0; 0 -1 1 0; 0 0 -1 1; 0 0 0 -1];
b = randn(n^3,1);
warning('off','solveKroneckerSum:spectralFallback')
[x,solver] = KroneckerSumSolver(J,b,3);
warning('on','solveKroneckerSum:spectralFallback')
assert( strcmp(solver,'bartels-stewart (spectral failed to meet tolerance)') )
assert( norm(x-KroneckerSumSolverDense(J,b,3))<1e-10*norm(x) )

% check that an unknown solver name throws an error
try
  KroneckerSumSolver(A,randn(n^2,1),2,'unknown');
  error('testSolveKroneckerSum:noError','expected an error')
catch err
  assert( ~strcmp(err.identifier,'testSolveKroneckerSum:noError') )
end
