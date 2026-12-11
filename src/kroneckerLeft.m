function [Y] = kroneckerLeft(M,B,method)
%kroneckerLeft multiplies a Kronecker product of matrices with a matrix.
%         Y = kron(M{1},kron(M{2},kron(M{3},...kron(M{d-1},M{d})))*B
%
%  Usage:  Y = kroneckerLeft(M,B)
%          Y = kroneckerLeft(M,B,method)
%
%  Variables:   M    a cell array of matrices where M{k} has size (n1(k),n2(k))
%                    or optionally,
%                    a constant matrix, where M = M{1} = M{2} = ... = M{d}.
%               B    a matrix with size (prod(n2),m)
%           method   (optional) 'auto', 'pagemtimes', 'tensorprod' or
%                    'permute', passed to kronModeProduct
%
%  The Kronecker product is never formed.  Each M{k} is applied to its own
%  index of B (viewed as a (d+1)-way array) with one matrix product, one
%  factor at a time, so the cost is sum_k n1(k)*prod(sizes)/... flops with
%  no recursion and no loop over the columns of B.
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  if ( nargin<3 )
    method = 'auto';
  end

  [nB,m] = size(B);

  if ( ~iscell(M) )                     % M{1} = M{2} = ... = M{d} = M
    n = size(M,2);
    d = round(log(nB)/log(n));
    if ( n^d~=nB )
      error('kroneckerLeft: size(B,1) = %d is not a power of size(M,2) = %d',nB,n)
    end
    M = repmat({M},1,d);
  end

  d  = length(M);
  n1 = cellfun(@(X) size(X,1),M);
  n2 = cellfun(@(X) size(X,2),M);
  if ( prod(n2)~=nB )
    error('kroneckerLeft: size(B,1) must equal prod(size(M{k},2)) = %d',prod(n2))
  end

  %  B(:,j) is an n2(d)-by-...-by-n2(1) array in column-major order (M{d} acts
  %  on the fastest index).  Apply M{k} to index k, from the fastest (k = d)
  %  to the slowest (k = 1); the faster indices already have size n1.
  Y = B(:);
  for k=d:-1:1
    a = prod(n1(k+1:d));                % faster indices, already transformed
    c = prod(n2(1:k-1))*m;              % slower indices and the columns of B
    Y = kronModeProduct(Y,M{k},a,c,method);
  end
  Y = reshape(Y,prod(n1),m);

end % function kroneckerLeft
