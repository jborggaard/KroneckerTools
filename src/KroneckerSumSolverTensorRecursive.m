function [x] = KroneckerSumSolverTensorRecursive(A,b,degree)
%KroneckerSumSolverTensorRecursive Kronecker sum solve with tensor_recursive.
%
%  Solves the N-way Lyapunov system
%
%     (kron(A,eye(n^(d-1))) + ... + kron(eye(n^(d-1)),A)) x = b,  d = degree,
%
%  with the recursive blocked algorithms of Chen and Kressner, "Recursive
%  blocked algorithms for linear systems with Kronecker product structure".
%  lyapunov_recursive is used if it is on the path, otherwise
%  laplace_recursive.  The software is available from
%  https://anchp.epfl.ch/index-html/software/misc (place the directory
%  tensor_recursive in the KroneckerTools directory).
%
%  Usage:  x = KroneckerSumSolverTensorRecursive(A,b,degree);
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  n  = size(A,1);
  Al = cell(1,degree);
  [Al{:}] = deal(A);
  B  = reshape(b,n*ones(1,degree));

  if ( exist('lyapunov_recursive','file')==2 )
    X = lyapunov_recursive(Al,B);
  elseif ( exist('laplace_recursive','file')==2 )
    X = laplace_recursive(Al,B);
  else
    error(['KroneckerSumSolverTensorRecursive: tensor_recursive was not ',...
           'found.  See https://anchp.epfl.ch/index-html/software/misc'])
  end

  x = real(X(:));

end % function KroneckerSumSolverTensorRecursive
