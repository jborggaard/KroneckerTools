%  Script to test the kronMonomialGradient function

addpath('../src')

n = 3;
h = 1e-6;
x = rand(n,1);

for d=2:5
  c = rand(1,n^d);                       % not symmetrized
  G = kronMonomialGradient(c,n,d);

  % compare with a centered finite difference of v(x) = c*kron(x,...,x)
  v  = @(z) c*KroneckerPower(z,d);
  fd = zeros(n,1);
  for i=1:n
    e = zeros(n,1);  e(i) = h;
    fd(i) = (v(x+e)-v(x-e))/(2*h);
  end
  err = norm(G*KroneckerPower(x,d-1) - fd)/norm(fd);
  assert( err<1e-8 )

  % for symmetrized coefficients, G = d*reshape(c,n,n^(d-1))
  cs = kronMonomialSymmetrize(c,n,d);
  err = norm(kronMonomialGradient(cs,n,d) - d*reshape(cs,n,n^(d-1)));
  assert( err<1e-12*norm(cs) )
end
