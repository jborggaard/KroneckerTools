%  Script to test the kronPolyPower function

addpath('../src')

n = 3;
m = 2;
x = rand(n,1);

c = {rand(m,n), [], rand(m,n^3)};        % u(x) = c{1}*x + c{3}*x^(3)
u = c{1}*x + c{3}*KroneckerPower(x,3);

for p=1:3
  C = kronPolyPower(c,p);
  assert( length(C)==3*p )

  % evaluate sum_q C{q} x^(q) (the empty entries are skipped)
  up = zeros(m^p,1);
  for q=1:length(C)
    if ( ~isempty(C{q}) )
      up = up + C{q}*KroneckerPower(x,q);
    end
  end
  err = norm(up - KroneckerPower(u,p))/norm(up);
  assert( err<1e-13 )
end

% truncation: only degrees <= maxDegree are kept
C = kronPolyPower(c,2,4);
assert( length(C)==4 && isempty(C{1}) && isempty(C{3}) )
assert( norm(C{2} - kron(c{1},c{1}))==0 )
assert( norm(C{4} - kron(c{1},c{3}) - kron(c{3},c{1}))<1e-14 )
