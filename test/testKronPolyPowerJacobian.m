%  Script to test the kronPolyPowerJacobian function

addpath('../src')

n = 3;
m = 2;
h = 1e-6;
x = rand(n,1);

c = {rand(m,n), rand(m,n^2)};            % u(x) = c{1}*x + c{2}*x^(2)
u = kronPolyEval(c,x);

for p=2:4
  J = kronPolyPowerJacobian(c,p,n);

  % evaluate dw/du(u(x)) = sum_q J{q} x^(q)
  Jx = zeros(m^p,m);
  for q=1:length(J)
    if ( ~isempty(J{q}) )
      Jx = Jx + reshape(reshape(J{q},m^p*m,n^q)*KroneckerPower(x,q),m^p,m);
    end
  end

  % compare with a centered finite difference of w(u) = u^(p)
  fd = zeros(m^p,m);
  for l=1:m
    e = zeros(m,1);  e(l) = h;
    fd(:,l) = (KroneckerPower(u+e,p)-KroneckerPower(u-e,p))/(2*h);
  end
  err = norm(Jx-fd)/norm(fd);
  assert( err<1e-8 )
end
