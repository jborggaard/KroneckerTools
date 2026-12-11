function [C] = kronPolyPower(c,p,maxDegree)
%kronPolyPower Coefficients of the p-th Kronecker power of a polynomial.
%
%  Given the coefficients of a Kronecker polynomial without a constant term,
%
%     u(x) = c{1}*x + c{2}*kron(x,x) + ... + c{d}*kron(x,...,x),
%
%  with each c{q} of size m-by-n^q, returns the coefficients of
%
%     kron(u(x),kron(u(x),...,u(x)))      (p copies of u)
%       = C{p}*kron(x,...,x) + ... + C{maxDegree}*kron(x,...,x),
%
%  where C{q} has size m^p-by-n^q.  Terms of degree higher than maxDegree are
%  dropped as they are formed; otherwise the intermediate blocks grow like
%  n^(p*d).  Entries of c may be empty (absent terms).  Entries C{q} with
%  q < p (or with no contributing terms) are returned empty.
%
%  Usage:  C = kronPolyPower(c,p,maxDegree);
%
%  Input Variables:
%     c         - cell array of polynomial coefficients, c{q} is m-by-n^q
%     p         - the Kronecker power (p >= 1)
%     maxDegree - (optional) the highest degree retained (default: all)
%
%  Returns:  C - cell array of coefficients, C{q} is m^p-by-n^q
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  if ( p<1 )
    error('kronPolyPower: p must be >= 1')
  end
  if ( nargin<3 || isempty(maxDegree) )
    maxDegree = Inf;
  end

  C = {};
  for q=1:min(length(c),maxDegree)
    if ( ~isempty(c{q}) )
      C = addToCell(C,q,c{q});
    end
  end

  for iter=2:p
    Cnext = {};
    for q1=1:length(C)
      if ( isempty(C{q1}) ), continue, end
      for q2=1:length(c)
        if ( isempty(c{q2}) || q1+q2>maxDegree ), continue, end
        Cnext = addToCell(Cnext,q1+q2,kron(C{q1},c{q2}));
      end
    end
    C = Cnext;
  end

end % function kronPolyPower


function [C] = addToCell(C,i,M)
%addToCell  C{i} = C{i} + M, extending the cell array C if needed.
  if ( length(C)<i || isempty(C{i}) )
    C{i} = M;
  else
    C{i} = C{i} + M;
  end
end % function addToCell
