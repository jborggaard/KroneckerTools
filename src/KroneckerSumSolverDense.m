function [x] = KroneckerSumSolverDense(A,b,degree)
%KroneckerSumSolverDense Solves a Kronecker sum system by assembling it.
%
%  Builds the n^d-by-n^d matrix
%
%     L = kron(A,eye(n^(d-1))) + ... + kron(eye(n^(d-1)),A),   d = degree,
%
%  and solves L*x = b with backslash.  The cost is O(n^(3d)), so this is
%  only practical for small n^d, but it is a useful reference solution.
%
%  Usage:  x = KroneckerSumSolverDense(A,b,degree);
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  n = size(A,1);
  L = zeros(n^degree);
  for j=1:degree
    L = L + kron(kron(eye(n^(j-1)),A),eye(n^(degree-j)));
  end

  x = L\b(:);

end % function KroneckerSumSolverDense
