function [Mv] = LyapProduct(M,v,d,method)
%LyapProduct Computes the product of an N-way Lyapunov matrix with a vector v
%
%     Given a matrix M, generate the product of its specialized Kronecker
%     sum matrix, aka its N-way Lyapunov matrix, in d dimensions.  Then
%     compute its product with the column vector v.
%
%   Usage:  [Mv] = LyapProduct(M,v,d);
%           [Mv] = LyapProduct(M,v,d,method);
%
%   Mv = (M x I x I ... I + I x M x I ... I + ... + I x ... x I x M)*v
%         |-- d terms --|   |-- d terms --|   ...   |-- d terms --|
%
%   M is m-by-n (it need not be square), I = eye(n), v has length n^d and
%   Mv has length m*n^(d-1).
%
%   Each term applies M to one Kronecker factor of v with a single matrix
%   product (kronModeProduct), instead of the earlier loop over the n^l
%   columns of a reshaped v.  The optional method ('auto', 'pagemtimes',
%   'tensorprod' or 'permute') is passed to kronModeProduct.
%
%   This arises in the Quadratic-Quadratic Regulator problem.
%
%   details are provided in
%     Borggaard and Zietsman, The Quadratic-Quadratic Regulator:
%       Proc. American Conference on Control, Denver, CO, 2020.
%
%   Details about how to run this function, including necessary libraries
%   and example scripts, can be found at https://github.com/jborggaard/QQR
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  if ( nargin<4 )
    method = 'auto';
  end

  [m,n] = size(M);
  if ( size(v,1) ~= n^d )
    error('The dimensions of v do not match the degree of the multiLyapunov matrix')
  end
  if ( d<2 )
    error('d must be >=2')
  end

  %  Term j has M in Kronecker position j (j=1 leftmost, i.e. slowest index).
  %  In column-major order v is an n^(d-j)-by-n-by-n^(j-1) array.
  Mv = zeros(m*n^(d-1),1);
  for j=1:d
    Mv = Mv + kronModeProduct(v,M,n^(d-j),n^(j-1),method);
  end

end % function LyapProduct


% to do: add the accumulator function here to save a few adds to 0.
