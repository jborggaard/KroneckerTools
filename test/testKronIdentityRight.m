%  Script to test the kronIdentityRight function

addpath('../src')

for trial=1:3
  r = randi(4);  p = randi(5);  q1 = randi(6);  q2 = randi(7);
  M = randn(r,p*q1);
  C = randn(q1,q2);
  err = norm(kronIdentityRight(M,p,C) - M*kron(eye(p),C));
  assert( err<1e-13*max(1,norm(M)*norm(C)) )
end
