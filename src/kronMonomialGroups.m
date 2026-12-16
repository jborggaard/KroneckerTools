function [G] = kronMonomialGroups(n,d)
%kronMonomialGroups Groups the entries of x^(d) that are the same monomial.
%
%  kronMonomialSymmetrize uses a "gather-average" operation.  This function
%  identifies the indices of all the entries corresponding to the same monomials.
%
%  The entries of kron(x,kron(x,...,x)) (d copies of the n-vector x) are
%  indexed by multi-indices (i_1,...,i_d).  Entries whose multi-indices are
%  permutations of each other are the same monomial.  This function labels
%  each entry with the linear index of the sorted multi-index (its canonical
%  representative), so that
%
%     G.key(j)        is the canonical index (in 1..n^d) of entry j,
%     G.canon         lists the distinct canonical indices (one per
%                     monomial, increasing), and
%     G.groupSize(i)  is the number of entries with canonical index
%                     G.canon(i).
%
%  (An n^d vector of counts was stored before; G.canon and G.groupSize
%  hold the same information in about n^d/d! entries.)
%
%  The groups depend only on (n,d).  They are computed once and kept in a
%  persistent cache, so repeated calls (e.g. from kronMonomialSymmetrize at
%  every degree of a PQR solve) are free.  The cache uses about 4*n^d
%  bytes per (n,d) pair (8*n^d once n^d >= 2^32); free it with  kronMonomialGroups('clear').
%
%  The multi-indices are sorted with a vectorized sorting network on the d
%  digit columns, which avoids sorting an n^d-by-d array row by row.
%
%  Usage:  G = kronMonomialGroups(n,d);
%          kronMonomialGroups('clear');   % clears the cache in this function
%
%  Author: Jeff Borggaard, Virginia Tech
%          Aided by Claude Code
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  persistent cache

  if ( ischar(n) && strcmp(n,'clear') )
    cache = [];
    if ( nargout>0 ), G = []; end
    return
  end

  if ( isempty(cache) )
    cache = struct('n',{},'d',{},'key',{},'canon',{},'groupSize',{});
  end
  for i=1:length(cache)
    if ( cache(i).n==n && cache(i).d==d )
      G = cache(i);
      return
    end
  end

  N = n^d;
  if ( N<2^32 )
    keyType = 'uint32';
  else
    keyType = 'double';
  end
  if ( n<256 )
    digitType = 'uint8';
  elseif ( n<65536 )
    digitType = 'uint16';
  else
    digitType = 'uint32';
  end

  %  digits of the linear index j-1 in base n, digit 1 is the slowest:
  %  digit k repeats each value n^(d-k) times, and the pattern n^(k-1) times
  D = cell(1,d);
  for k=1:d
    D{k} = repmat(repelem(cast((0:n-1).',digitType),n^(d-k)),n^(k-1),1);
  end

  %  sort the digits with a bubble-sort network of elementwise min/max
  for pass=1:d-1
    for k=1:d-pass
      lo = min(D{k},D{k+1});
      D{k+1} = max(D{k},D{k+1});
      D{k} = lo;
    end
  end

  %  canonical (sorted) linear index, 1-based
  key = ones(N,1,keyType);
  for k=1:d
    key = key + cast(D{k},keyType)*cast(n^(d-k),keyType);
    D{k} = [];
  end

  count = accumarray(double(key),1,[N,1]);
  canon = find(count);
  groupSize = count(canon);
  clear count

  G = struct('n',n,'d',d,'key',key,'canon',canon,'groupSize',groupSize);
  cache(end+1) = G;

end % function kronMonomialGroups
