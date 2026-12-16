function [x,converged] = KroneckerSumSolverSpectral(A,b,degree,tol,E)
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
%  a time (one matrix product and one transpose per mode).  For large n and
%  n^d, and always once n^d >= sizeHuge, with kroneckerLeft and LyapProduct
%  (kronModeProduct), which need the fewest full-size temporaries.  The
%  speed crossover constants below come from single-threaded Octave timings
%  and may be tuned for MATLAB.
%
%  Memory: the eigenvalue sums are never stored as an n^d vector (the
%  division is done in column blocks), and arrays are released as soon as
%  they are no longer needed.  Besides b and x, the solver holds at most
%  three n^d arrays at a time.  Enter tol = Inf to skip the residual check, 
%  which saves one more n^d array and one Kronecker sum product.
%
%  With E (invertible), the Kronecker sum uses A/E = A*inv(E) in place of A.
%  The eigenvectors come from the generalized eigenproblem A'*W = E'*W*Lambda
%  (eig(A',E'), QZ), so that A/E = inv(W)'*Lambda*W' with V = inv(W)'; A/E is
%  not evaluated to compute transforms (only the residual check uses the n-by-n
%  matrix A/E).  This is the form needed for FEM models with linear terms
%  E x' = A x, whose value-function equations involve (E\A)' = A'/E'.
%
%  This costs O(d*n^(d+1)) but loses accuracy when V is ill-conditioned
%  (e.g., A far from normal).  The relative residual norm(b-L*x)/norm(b) is
%  checked against tol, and converged = false if it is too large or V is
%  numerically singular.  This is reported back to KroneckerSumSolver which
%  then falls back to the Bartels-Stewart solver.
%
%  Usage:  [x,converged] = KroneckerSumSolverSpectral(A,b,degree,tol);
%          [x,converged] = KroneckerSumSolverSpectral(A,b,degree,tol,E);
%
%  Inputs:
%     A,b,degree  the Kronecker sum system (see KroneckerSumSolver)
%     tol         (optional) relative residual tolerance (default 1e-8);
%                 =Inf skips the residual check (then converged==true)
%     E           (optional) invertible n-by-n matrix, or [] for the identity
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
  if ( nargin<5 )
    E = [];
  end

  n = size(A,1);
  b = b(:);
  converged = true;

  if ( n==1 || degree==1 )
    if ( ~isempty(E) ), A = A/E; end
    if ( n==1 ), x = b/(degree*A); else, x = A\b; end
    return
  end

  if ( isempty(E) )
    [V,D] = eig(full(A));
    lambda = diag(D);
    [V,lambda] = realEigenbasis(V,lambda);
    Vinv = [];
  else
    %  A'*W = E'*W*D, so A/E = inv(W)'*D*W': V = inv(W)', inv(V) = W'
    [W,D] = eig(full(A).',full(E).');
    lambda = diag(D);
    [W,lambda] = realEigenbasis(W,lambda);
    V = [];
  end
  if ( isempty(E) )
    ok = all(isfinite(V(:))) && rcond(V)>=1e-14;
  else
    ok = all(isfinite(W(:))) && all(isfinite(lambda)) && rcond(W)>=1e-14;
  end
  if ( ~ok )
    x = zeros(n^degree,1);
    converged = false;
    return
  end
  if ( isempty(E) )
    Vinv = inv(V);
  else
    Vinv = W.';
    V    = inv(W).';
  end

  %  crossover between tensor-mode products and kroneckerLeft/LyapProduct
  nBig       = 48;     % kroneckerLeft only pays off for n >= nBig ...
  nLyap      = 24;     % ... LyapProduct for n >= nLyap ...
  sizeBig    = 2e6;    % ... and n^d >= sizeBig
  sizeHuge   = 2.5e7;  % when n^d >= sizeHuge (200 MB per vector) always use
                       % kroneckerLeft/LyapProduct for their low memory req'd.
  N = n^degree;
  useKronLeft = ( n>=nBig  && N>=sizeBig ) || N>=sizeHuge;
  useLyap     = ( n>=nLyap && N>=sizeBig ) || N>=sizeHuge;

  %  apply kron(inv(V),...,inv(V)), divide by the eigenvalue sums, then
  %  apply kron(V,...,V)
  if ( useKronLeft )
    x = kroneckerLeft(Vinv,b);
  else
    x = applyKronPower(Vinv,b,n,degree);
  end

  x = divideByEigenvalueSums(x,lambda,n,degree);

  if ( useKronLeft )
    x = kroneckerLeft(V,x);
  else
    x = applyKronPower(V,x,n,degree);
  end
  if ( ~isreal(x) ), x = real(x); end

  %  check solution residual
  if ( ~isfinite(tol) ) 
    return
  end

  if ( ~isempty(E) ), A = full(A)/full(E); end   % n-by-n, for the residual only
  if ( useLyap )
    r = LyapProduct(A,x,degree);
  else
    r = applyKronSum(A,x,n,degree);
  end
  r = r - b;
  converged = norm(r)<=tol*max(norm(b),realmin);

end % function KroneckerSumSolverSpectral


function [y] = divideByEigenvalueSums(y,lambda,n,d)
%divideByEigenvalueSums  y ./ (lambda(i_1)+...+lambda(i_d)), ordered like
%  kron(x,...,x), without forming the n^d vector of sums.  With y viewed as
%  an n-by-n^(d-1) matrix, row r goes with lambda(r) (the last Kronecker
%  factor varies fastest) and column c with the sum s(c) over the first d-1
%  factors, so blocks of columns are divided in place.
  s = lambda;                                  % sums for d-1 factors
  for j=2:d-1
    s = reshape(s.' + lambda,[],1);            % kron(s,ones) + kron(ones,lambda)
  end
  y  = reshape(y,n,[]);
  nc = size(y,2);
  blk = max(1,floor(2^20/n));                  % about 1e6 entries per block
  for c0=1:blk:nc
    c = c0:min(c0+blk-1,nc);
    y(:,c) = y(:,c)./(lambda + s(c).');
  end
  y = y(:);
end % function divideByEigenvalueSums


function [T] = applyKronPower(M,T,n,d)
%applyKronPower  y = kron(M,kron(M,...,M))*y  (d copies of M), by tensor modes.
%  Each step applies M to the leading mode and moves that mode to the end
%  with one transpose, so after d steps the modes are back in order.  The
%  same M acts on every mode, so the order of the modes does not matter.
  for j=1:d
    T = (M*reshape(T,n,[])).';
  end
  T = T(:);
end % function applyKronPower


function [Y] = applyKronSum(M,X,n,d)
%applyKronSum  y = (kron(M,I,...,I) + ... + kron(I,...,I,M))*x, by tensor modes
%  (the same product as LyapProduct(M,x,d)).  X and the sum Y are both
%  rotated one mode per step, as in applyKronPower.
  Y = zeros(n,numel(X)/n);
  for j=1:d
    X = reshape(X,n,[]);
    Y = reshape(Y,n,[]) + M*X;
    X = X.';
    Y = Y.';
  end
  Y = Y(:);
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
