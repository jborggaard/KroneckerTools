%  Script to test the tensor-mode versions of kroneckerLeft and LyapProduct
%  against explicit Kronecker products, for every available method.

addpath('../src')

methods = {'auto','permute','loop'};
if ( exist('pagemtimes')>=2 ), methods{end+1} = 'pagemtimes'; end
if ( exist('tensorprod')>=2 ), methods{end+1} = 'tensorprod'; end

for i=1:length(methods)
  meth = methods{i};

  % LyapProduct, square and rectangular M
  for d=2:5
    for mn = [3 3; 5 3]'
      m = mn(1);  n = mn(2);
      M = randn(m,n);  v = randn(n^d,1);
      L = zeros(m*n^(d-1),n^d);
      for j=1:d
        L = L + kron(kron(eye(n^(j-1)),M),eye(n^(d-j)));
      end
      err = norm(LyapProduct(M,v,d,meth) - L*v)/norm(L*v);
      assert( err<1e-13, sprintf('LyapProduct %s d=%d',meth,d) )
    end
  end

  % kroneckerLeft, a cell of rectangular matrices and several columns
  M = {randn(2,3), randn(4,2), randn(3,3), randn(1,2)};
  K = kron(M{1},kron(M{2},kron(M{3},M{4})));
  B = randn(size(K,2),3);
  err = norm(kroneckerLeft(M,B,meth) - K*B)/norm(K*B);
  assert( err<1e-13, sprintf('kroneckerLeft (cell) %s',meth) )

  % kroneckerLeft, a constant matrix
  for d=2:4
    A = randn(3,4);
    K = A;  for j=2:d, K = kron(K,A); end
    B = randn(4^d,2);
    err = norm(kroneckerLeft(A,B,meth) - K*B)/norm(K*B);
    assert( err<1e-13, sprintf('kroneckerLeft (constant) %s d=%d',meth,d) )
  end
end
