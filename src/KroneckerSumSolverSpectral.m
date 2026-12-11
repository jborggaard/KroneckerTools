function [x,converged] = KroneckerSumSolverSpectral(A,b,degree,tol)
%KroneckerSumSolverSpectral Solves a Kronecker sum system by diagonalizing A.
%
%  With A = V*diag(lambda)/V, the Kronecker sum
%
%     L = kron(A,eye(n^(d-1))) + ... + kron(eye(n^(d-1)),A),   d = degree,
%
%  is diagonalized by kron(V,...,V), with eigenvalues
%  lambda(i_1) + ... + lambda(i_d).  So
%
%     x = kron(V,...,V) * ( (kron(inv(V),...,inv(V))*b) ./ lambdaSums ).
%
%  The Kronecker products and the residual are applied in one of two ways,
%  chosen by size.  For small n, or when n^d is moderate, one tensor mode at
%  a time (a permute and one matrix product per mode, as in the original
%  kron_sum_solve.m).  For large n and n^d, with kroneckerLeft and
%  LyapProduct, which avoid the permuted copies of the n^d array.  The
%  crossover constants below come from single-threaded Octave timings
%  (speed-analysis/results/crossover.txt) and may be tuned for MATLAB.
%
%  This costs O(d*n^(d+1)) but loses accuracy when V is ill conditioned
%  (e.g., A far from normal).  The relative residual norm(b-L*x)/norm(b) is
%  checked against tol, and converged = false if it is too large or V is
%  numerically singular.  solveKroneckerSum then falls back to the
%  Bartels-Stewart solver.
%
%  Usage:  [x,converged] = KroneckerSumSolverSpectral(A,b,degree,tol);
%
%  Inputs:
%     A,b,degree  the Kronecker sum system (see solveKroneckerSum)
%     tol         (optional) relative residual tolerance (default 1e-8)
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  if ( nargin<4 || isempty(tol) )
    tol = 1e-8;
  end

  n = size(A,1);
  b = b(:);
  converged = true;

  if ( n==1 )
    x = b/(degree*A);
    return
  end
  if ( degree==1 )
    x = A\b;
    return
  end

  [V,D] = eig(full(A));
  lambda = diag(D);
  [V,lambda] = realEigenbasis(V,lambda);
  if ( any(~isfinite(V(:))) || rcond(V)<1e-14 )
    x = zeros(n^degree,1);
    converged = false;
    return
  end

  %  sums of eigenvalues, ordered like kron(x,...,x)
  lambdaSums = lambda;
  for j=2:degree
    lambdaSums = kron(lambdaSums,ones(n,1)) + kron(ones(n^(j-1),1),lambda);
  end

  %  crossover between tensor-mode products and kroneckerLeft/LyapProduct
  nBig       = 48;     % kroneckerLeft only pays off for n >= nBig ...
  nLyap      = 24;     % ... LyapProduct for n >= nLyap ...
  sizeBig    = 2e6;    % ... and n^d >= sizeBig
  N = n^degree;
  useKronLeft = ( n>=nBig  && N>=sizeBig );
  useLyap     = ( n>=nLyap && N>=sizeBig );

  %  apply kron(inv(V),...,inv(V)), divide, then apply kron(V,...,V)
  if ( useKronLeft )
    y = kroneckerLeft(inv(V),b);
    x = real(kroneckerLeft(V,y./lambdaSums));
  else
    y = applyKronPower(inv(V),b,n,degree);
    x = real(applyKronPower(V,y./lambdaSums,n,degree));
  end

  if ( useLyap )
    r = b - LyapProduct(A,x,degree);
  else
    r = b - applyKronSum(A,x,n,degree);
  end
  converged = norm(r)<=tol*max(norm(b),realmin);

end % function KroneckerSumSolverSpectral


function [y] = applyKronPower(M,y,n,d)
%applyKronPower  y = kron(M,kron(M,...,M))*y  (d copies of M), by tensor modes.
%  The same M acts on every mode, so the order of the modes does not matter.
  T = reshape(y,n*ones(1,d));
  for j=1:d
    perm = [j, 1:j-1, j+1:d];
    Tj = reshape(M*reshape(permute(T,perm),n,[]),n*ones(1,d));
    T  = ipermute(Tj,perm);
  end
  y = T(:);
end % function applyKronPower


function [y] = applyKronSum(M,x,n,d)
%applyKronSum  y = (kron(M,I,...,I) + ... + kron(I,...,I,M))*x, by tensor modes
%  (the same product as LyapProduct(M,x,d)).
  X = reshape(x,n*ones(1,d));
  Y = zeros(size(X));
  for j=1:d
    perm = [j, 1:j-1, j+1:d];
    Yj = reshape(M*reshape(permute(X,perm),n,[]),n*ones(1,d));
    Y  = Y + ipermute(Yj,perm);
  end
  y = Y(:);
end % function applyKronSum


function [V,lambda] = realEigenbasis(V,lambda)
%realEigenbasis  Return a real eigenbasis when A has (nearly) repeated real
%  eigenvalues that eig reports with tiny imaginary parts or complex
%  eigenvectors.  A real A with an exactly repeated real eigenvalue (e.g.,
%  modes that a symmetric actuator layout cannot reach) may come back from
%  LAPACK as a pair lambda +/- i*eps with eigenvectors v, conj(v).  Any basis
%  of that invariant subspace diagonalizes A, so the pair is replaced by an
%  orthonormal basis of span{real(v1),imag(v1),real(v2),imag(v2)}, and the
%  eigenvalues are taken real.  This keeps the transforms in real arithmetic
%  (complex arithmetic roughly doubles the cost of each mode product).
%  Genuinely complex eigenvalues are left alone.
  if ( isreal(V) && isreal(lambda) ), return, end
  if ( max(abs(imag(lambda))) > 1e-10*max(abs(lambda)) ), return, end
  lambda = real(lambda);
  bad  = find(any(imag(V)~=0,1));
  done = false(1,size(V,2));
  for j=bad
    if ( done(j) ), continue, end
    %  columns with the same eigenvalue (to rounding) as column j
    grp = bad(~done(bad) & abs(lambda(bad).'-lambda(j))<=1e-10*max(abs(lambda)));
    W = [real(V(:,grp)), imag(V(:,grp))];
    [U,~,~] = svd(W,0);
    V(:,grp) = U(:,1:numel(grp));
    done(grp) = true;
  end
  V = real(V);
end % function realEigenbasis
