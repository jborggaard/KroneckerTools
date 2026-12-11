function [J] = kronPolyPowerJacobian(c,p,n,maxDegree)
%kronPolyPowerJacobian Jacobian of a Kronecker power, composed with u(x).
%
%  For the Kronecker power  w(u) = kron(u,kron(u,...,u))  (p copies of u),
%  the Jacobian dw/du is an m^p-by-m matrix that is a polynomial in u.
%  Composing with a Kronecker polynomial without a constant term,
%
%     u(x) = c{1}*x + c{2}*kron(x,x) + ... + c{d}*kron(x,...,x),
%
%  gives a polynomial in x,
%
%     dw/du(u(x)) = sum_q  J{q} x^(q),
%
%  where J{q} has size [m^p, m, n^q] and J{q}(:,l,:) holds the m^p-by-n^q
%  coefficients of dw/du_l at degree q.  The product rule gives
%
%     dw/du_l = sum_{j=1}^p  kron(u^(j-1), kron(e_l, u^(p-j))).
%
%  Terms of degree higher than maxDegree are dropped.  Since p >= 2, every
%  term has degree q >= p-1 >= 1 (the case p=1 is the constant eye(m)).
%
%  Usage:  J = kronPolyPowerJacobian(c,p,n,maxDegree);
%
%  Input Variables:
%     c         - cell array of polynomial coefficients, c{q} is m-by-n^q
%     p         - the Kronecker power (p >= 2)
%     n         - number of variables in x
%     maxDegree - (optional) the highest degree retained (default: all)
%
%  Returns:  J - cell array, J{q} has size [m^p, m, n^q]
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  if ( p<2 )
    error('kronPolyPowerJacobian: p must be >= 2')
  end
  if ( nargin<4 || isempty(maxDegree) )
    maxDegree = Inf;
  end

  m  = 0;
  for q=1:length(c)
    if ( ~isempty(c{q}) ), m = size(c{q},1); break, end
  end
  if ( m==0 )
    J = {};
    return
  end
  Im = eye(m);

  J = {};
  for j=1:p                         % which copy of u is differentiated
    left  = powerWithConstant(c,j-1,maxDegree);
    right = powerWithConstant(c,p-j,maxDegree);
    for iL=1:length(left)           % left{iL} has degree qL = iL-1
      if ( isempty(left{iL}) ), continue, end
      for iR=1:length(right)
        if ( isempty(right{iR}) ), continue, end
        qL = iL-1;
        qR = iR-1;
        q  = qL+qR;
        if ( q>maxDegree ), continue, end

        %  columns of M are ordered (iL,l,iR) with iR fastest
        M  = kron(kron(left{iL},Im),right{iR});
        Mt = reshape(M,[m^p, n^qR, m, n^qL]);
        Mt = reshape(permute(Mt,[1,3,2,4]),[m^p, m, n^q]);
        J  = addToCell(J,q,Mt);
      end
    end
  end

end % function kronPolyPowerJacobian


function [C] = powerWithConstant(c,p,maxDegree)
%powerWithConstant  Coefficients of u^(p) indexed by degree+1 (allows p=0).
  if ( p==0 )
    C = {1};
  else
    C = [{[]}, kronPolyPower(c,p,maxDegree)];
  end
end % function powerWithConstant


function [C] = addToCell(C,i,M)
%addToCell  C{i} = C{i} + M, extending the cell array C if needed.
  if ( length(C)<i || isempty(C{i}) )
    C{i} = M;
  else
    C{i} = C{i} + M;
  end
end % function addToCell
