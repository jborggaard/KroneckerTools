function [Y] = kronIdentityRight(M,p,C)
%kronIdentityRight Computes M*kron(eye(p),C) without forming the Kronecker product
%
%  Given M of size r-by-(p*q1) and C of size q1-by-q2, returns
%
%     Y = M*kron(eye(p),C),      of size r-by-(p*q2).
%
%  This arises when a polynomial term acts on kron(x^(a),u(x)^(b)), and p = n^a.
%  Forming N = kron(eye(p),C) explicitly would cost O(p^2*q1*q2) memory and CPU.
%  Using Kronecker identities, the product costs O(r*p*q1*q2) without building N.
%
%  Usage:  Y = kronIdentityRight(M,p,C);
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  [r,pq1] = size(M);
  [q1,q2] = size(C);
  if ( pq1~=p*q1 )
    error('kronIdentityRight: M must have p*size(C,1) = %d columns',p*q1)
  end

  %  columns of M are ordered (i,j), i=1..p, j=1..q1, with j fastest
  T = reshape(M,r,q1,p);
  T = reshape(permute(T,[1,3,2]),r*p,q1)*C;      % (r*p)-by-q2
  Y = reshape(permute(reshape(T,r,p,q2),[1,3,2]),r,p*q2);

end % function kronIdentityRight
