function [x,solver] = KroneckerSumSolver(A,b,degree,solver,E)
%solveKroneckerSum Solves an N-way Lyapunov (Kronecker sum) system.
%
%  Solves the linear system
%
%     (kron(A,eye(n^(k-1))) + kron(eye(n),kron(A,eye(n^(k-2)))) + ...
%                                     + kron(eye(n^(k-1)),A)) x = b
%
%  with d = degree, by sending it to one of the solvers below.  With a fifth
%  argument E (invertible), A is replaced by A/E = A*inv(E) in the Kronecker
%  sum.  For a descriptor system E x' = F x the value-function equations use
%  (E\F)' = F'/E', i.e. solveKroneckerSum(F',b,d,solver,E').  The spectral
%  solver then uses the generalized eigenproblem of the pencil (A',E') and
%  never forms A/E; the other solvers form the n-by-n matrix A/E.  This is the
%  single entry point for Kronecker sum solves in QQR and KroneckerTools.
%
%  Usage:  x = KroneckerSumSolver(A,b,degree);
%          [x,solver] = KroneckerSumSolver(A,b,degree,solver);
%          [x,solver] = KroneckerSumSolver(A,b,degree,solver,E);
%
%  Inputs:
%     A       an n-by-n matrix (or a cell array whose entries all equal A,
%             as used in the bartels-stewart option)
%     b       right-hand side of length n^degree
%     degree  number of terms k in the Kronecker sum (k >= 1)
%     solver  (optional) one of
%        'default'           'spectral', falling back to 'bartels-stewart'
%        'dense'             assemble the n^k-by-n^k matrix and use
%                            backslash (KroneckerSumSolverDense)
%        'bartels-stewart'   k-way Bartels-Stewart algorithm
%                            (KroneckerSumSolverBartelsStewart)
%        'tensor-recursive'  recursive blocked solver by Chen and Kressner
%                            (KroneckerSumSolverTensorRecursive), which
%                            needs the optional tensor_recursive directory
%        'spectral'          diagonalize A and divide by sums of eigenvalues
%                            (KroneckerSumSolverSpectral).  If the relative
%                            residual exceeds 1e-8, or the eigenvectors are
%                            numerically singular, a warning is issued and
%                            the system is solved by 'bartels-stewart'.
%        'adi'               recursive ADI solver (KroneckerSumSolverADI,
%                            not yet implemented)

%        Case, hyphens, underscores and spaces are ignored, so 'BartelsStewart'
%        and 'bartels' work as well.  The older names 'LyapunovRecursive'
%        and 'LaplaceRecursive' select the tensor-recursive solver.
%
%     E       (optional) an invertible n-by-n matrix (e.g. a FEM mass
%             matrix); [] or omitted means the identity
%
%  Outputs:
%     x       the solution, a column of length n^degree
%     solver  the solver that was used (useful with 'default')
%
%  The 'default' choice is 'spectral' (with the Bartels-Stewart fallback).
%  In PQR, A is the transposed closed-loop matrix (A+B*k{1})', which is
%  stable but usually non-normal, so the residual is tested.
%
%  To add a solver, write KroneckerSumSolverXxx(A,b,degree) and add a case
%  below.
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  Version: 2.0
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  if ( iscell(A) )
    A = A{1};
  end
  if ( nargin<4 || isempty(solver) )
    solver = 'default';
  end
  if ( nargin<5 )
    E = [];
  end
  
  n = size(A,1);
  validateattributes(A,{'numeric'},{'size',[n,n]});
  if ( numel(b)~=n^degree )
    error('solveKroneckerSum: b must have length n^degree = %d',n^degree)
  end
  b = b(:);

  key = lower(regexprep(solver,'[-_ ]','')); % clean up the input

  if ( strcmp(key,'default') )
    key = 'spectral';
  end

  %  every solver except spectral works with the explicit matrix A/E
  if ( ~isempty(E) && ~strcmp(key,'spectral') )
    A = A/E;
  end

  switch key
    case 'dense'
      solver = 'dense';
      x = KroneckerSumSolverDense(A,b,degree);

    case {'bartelsstewart','bartels','bs'}
      solver = 'bartels-stewart';
      if ( degree==1 )
        x = A\b;
      else
        Al = cell(1,degree);
        [Al{:}] = deal(A);
        x = KroneckerSumSolverBartelsStewart(Al,b,degree);
      end

    case {'tensorrecursive','lyapunovrecursive','laplacerecursive'}
      solver = 'tensor-recursive';
      x = KroneckerSumSolverTensorRecursive(A,b,degree);

    case 'spectral'
      solver = 'spectral';
      [x,converged] = KroneckerSumSolverSpectral(A,b,degree,[],E);
      if ( ~converged )
        if ( ~isempty(E) ), A = A/E; end
        warning('solveKroneckerSum:spectralFallback',...
                ['solveKroneckerSum: the spectral solve was inaccurate ',...
                 '(degree %d), using bartels-stewart instead'],degree)
        solver = 'bartels-stewart (spectral fallback)';
        Al = cell(1,degree);
        [Al{:}] = deal(A);
        x = KroneckerSumSolverBartelsStewart(Al,b,degree);
      end

    case 'adi'
      solver = 'adi';
      if ( exist('KroneckerSumSolverADI','file')~=2 )
        error('solveKroneckerSum: the ADI solver KroneckerSumSolverADI is not available yet')
      end
      x = KroneckerSumSolverADI(A,b,degree);

    otherwise
      error('solveKroneckerSum: unknown solver ''%s''',solver)
  end

  x = x(:);

end % function KroneckerSumSolver
