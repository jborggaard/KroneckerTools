function [c] = kronMonomialSymmetrize(c, b, d, verbose)
%kronMonomialSymmetrize Symmetrization of Kronecker coefficients.
%
%  Replaces each coefficient of a Kronecker monomial of degree d by the
%  average over all coefficients that multiply the same monomial, e.g. with
%  b = 2, d = 2:  c = [1 1 0 2]  becomes  [1 0.5 0.5 2].
%
%  Input Variables:
%     c - coefficients of the Kronecker polynomial, a row or column vector
%         with b^d entries, or a matrix with b^d columns (each row is
%         symmetrized)
%     b - number of variables in the multinomial
%     d - degree of the multinomial terms
%
%  Returns: symmetrized coefficients of the multinomial (same shape as c)
%
%  The monomial groups come from kronMonomialGroups, which computes them
%  once per (b,d) and caches them, so repeated calls are cheap.
%
%  Authors: John Burkardt, University of Pittsburgh
%           Jeff Borggaard, Virginia Tech
%           Gemini Code Assist, used Dec 2025
%
%  Licence: MIT
%
%  Documented at: https://people.sc.fsu.edu/~jburkardt/m_src/vector/vector.html
%
%  Part of the KroneckerTools repository.
%%

  % preprocess the inputs
  if ( nargin < 4 )
    verbose = false;
  end
  if ( nargin < 3 )
    error('kronMonomialSymmetrize expects 3 consistent inputs: coefficients, number of variables, and degree')
  end

  n = b^d;
  if ( isvector(c) && numel(c)==n )
    isRow = isrow(c);
    c = c(:).';
  elseif ( size(c,2)==n )
    isRow = true;
  else
    error('Input c has %d entries (or columns), but expected b^d = %d', numel(c), n);
  end

  if ( verbose )
    fprintf('Symmetrizing %d row(s) of size %d (b=%d, d=%d)...\n', size(c,1), n, b, d);
  end

  if ( d<=1 )
    if ( ~isRow ), c = c.'; end
    return
  end

  %  average over each group: sum, divide at the canonical entries only,
  %  then gather back (requires about two n^d temporaries besides c and the key)
  G   = kronMonomialGroups(b,d);
  key = G.key;
  for r=1:size(c,1)
    sums   = accumarray(key, c(r,:).', [n,1]);
    sums(G.canon) = sums(G.canon)./G.groupSize;
    c(r,:) = sums(key).';
  end

  % return the symmetrized coefficients in the same form (row or column)
  if ( ~isRow )
    c = c.';
  end

end
