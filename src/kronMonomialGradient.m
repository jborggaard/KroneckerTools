function [G] = kronMonomialGradient(c,n,d)
%kronMonomialGradient Coefficients of the gradient of a Kronecker monomial.
%
%  Given the coefficients c of a homogeneous Kronecker polynomial of degree d,
%
%     v(x) = c*kron(x,kron(x,...,x))              (d copies of x),
%
%  returns the n-by-n^(d-1) matrix G such that
%
%     \nabla_x v(x).' = G*kron(x,kron(x,...,x))    (d-1 copies of x),
%
%  i.e., G(i,:) holds the coefficients of dv/dx_i.  The coefficients c do not need
%  to be symmetrized (using e.g. kronMonomialSymmetrize).  If they are, then
%  G = d*reshape(c,n,n^(d-1)).
%
%  Usage:  G = kronMonomialGradient(c,n,d);
%
%  Input Variables:
%     c - coefficients of the monomial, size (1,n^d) or (n^d,1)
%     n - number of variables
%     d - degree of the monomial (d >= 1)
%
%  Output Variables:  
%     G - gradient coefficient matrix of size (n,n^(d-1))
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  if ( numel(c) ~= n^d )
    error('kronMonomialGradient: expected %d coefficients, got %d',n^d,numel(c))
  end
  if ( d<1 )
    error('kronMonomialGradient: d must be >= 1')
  end

  if ( d==1 )
    G = c(:);
    return
  end

  %  In column-major order, T(i_d,...,i_1) = c(i_1,...,i_d) where the
  %  last index i_d of kron(x,...,x) varies fastest.  Differentiating with
  %  respect to the copy of x in each slot moves that slot to the front.
  T = reshape(c,n*ones(1,d));

  G = zeros(n,n^(d-1));
  for j=1:d
    perm = [j, 1:j-1, j+1:d];
    G = G + reshape(permute(T,perm),n,n^(d-1));
  end

end % function kronMonomialGradient


% to do, bring in the add helper function to save one matrix addition
