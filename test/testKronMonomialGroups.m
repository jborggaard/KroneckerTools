%  Script to test kronMonomialGroups and the cached kronMonomialSymmetrize

addpath('../src')

for nd = [2 2; 3 3; 4 2; 3 5; 1 4]'
  n = nd(1);  d = nd(2);  N = n^d;

  % brute force: sorted multi-index of every entry
  idx = zeros(N,d);
  t = (0:N-1).';
  for k=d:-1:1
    idx(:,k) = mod(t,n);
    t = floor(t/n);
  end
  canon = sort(idx,2)*(n.^(d-1:-1:0)).' + 1;

  G = kronMonomialGroups(n,d);
  assert( isequal(double(G.key),canon) )
  assert( isequal(G.count,accumarray(canon,1,[N,1])) )

  % symmetrize: average over each group, rows of a matrix independently
  c = randn(3,N);
  cs = kronMonomialSymmetrize(c,n,d);
  for r=1:3
    ref = accumarray(canon,c(r,:).',[N,1])./accumarray(canon,1,[N,1]);
    assert( norm(cs(r,:).'-ref(canon))<1e-14*norm(c(r,:)) )
  end

  % row and column vectors keep their shape; symmetrizing twice changes nothing
  assert( isequal(size(kronMonomialSymmetrize(c(1,:).',n,d)),[N,1]) )
  assert( norm(kronMonomialSymmetrize(cs,n,d)-cs)<1e-14*norm(cs) )
end

% the cache can be cleared
kronMonomialGroups('clear');
G = kronMonomialGroups(3,3);
assert( G.n==3 && G.d==3 )
