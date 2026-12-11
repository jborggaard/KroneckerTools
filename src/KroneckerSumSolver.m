function [x,solver] = KroneckerSumSolver(A,b,degree,solver,tol)
%KroneckerSumSolver Solves a k-way Lyapunov (Kronecker sum) system.
%
%  Solves the linear system
%
%     (kron(A,eye(n^(k-1))) + kron(eye(n),kron(A,eye(n^(k-2)))) + ...
%                                     + kron(eye(n^(k-1)),A)) x = b
%
%  with k = degree, by sending it to one of the solvers below.  This is the
%  single entry point for Kronecker sum solves in QQR and KroneckerTools.
%
%  Usage:  x = KroneckerSumSolver(A,b,degree);
%          [x,solver] = KroneckerSumSolver(A,b,degree,solver);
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
%        and 'bartels' work as well.  The options 'LyapunovRecursive'
%        and 'LaplaceRecursive' from prior versions select the 
%        tensor-recursive solver.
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
  if ( nargin<5 || isempty(tol) )
    tol    = 1e-8;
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
      [x,converged] = KroneckerSumSolverSpectral(A,b,degree,tol);
      if ( ~converged )
        st = ['The spectral solver was inaccurate, passing problem to ',...
             sprintf('the (degree %d) bartels-stewart instead',degree)];
        warning(st)
        solver = 'bartels-stewart (spectral failed to meet tolerance)';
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
