function [Y] = kronModeProduct(X,M,a,c,method)
%kronModeProduct Applies a matrix to the middle index of a 3-way array.
%
%  Given X with numel(X) = a*n*c, viewed in column-major order as an
%  a-by-n-by-c array, and M of size m-by-n, returns Y viewed as a-by-m-by-c:
%
%     Y(i,:,k) = (M*X(i,:,k).').'      for every i and k,
%
%  i.e. Y = kron(eye(c),kron(M,eye(a)))*X(:).  This is the kernel of a
%  Kronecker product acting on one factor (one "mode"), used by LyapProduct
%  and kroneckerLeft.  Y is returned as a column of length a*m*c.
%
%  Usage:  Y = kronModeProduct(X,M,a,c);
%          Y = kronModeProduct(X,M,a,c,method);
%          kronModeProduct('default',method);   % what 'auto' means from now on
%          kronModeProduct('default','auto');   % restore the automatic choice
%
%  method (optional) selects the implementation:
%     'auto'        (default) 'pagemtimes' if available; otherwise 'loop'
%                   when there are no more pages than page rows (c <= a) or
%                   when the array is huge (a*n*c >= 2.5e7, where 'loop'
%                   needs one full-size temporary instead of three), else
%                   'permute'
%     'pagemtimes'  pagemtimes(X,M.') on the a-by-n-by-c pages (MATLAB R2020b+)
%     'tensorprod'  tensorprod(X,M,2,2) followed by a permute  (MATLAB R2022a+)
%     'permute'     permute, one matrix product, permute back  (any version,
%                                                               including Octave)
%     'loop'        a loop over the c pages, X(:,:,k)*M.' (any version; what
%                   pagemtimes does internally, so it wins when pages are big)
%
%  All methods give the same result up to rounding; the choice only affects
%  speed.  The cases a = 1 and c = 1 need no permutation and are handled
%  directly by a single matrix product.
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the KroneckerTools repository: github.com/jborggaard/KroneckerTools
%%

  persistent hasPagemtimes defaultMethod
  if ( isempty(hasPagemtimes) )
    hasPagemtimes = exist('pagemtimes')>=2;    % file or built-in
    defaultMethod = 'auto';
  end
  if ( ischar(X) && strcmp(X,'default') )      % set the default (benchmarks)
    defaultMethod = M;
    Y = [];
    return
  end
  if ( nargin<5 || isempty(method) )
    method = 'auto';
  end

  [m,n] = size(M);

  if ( c==1 )                                  % slowest mode
    Y = reshape(reshape(X,a,n)*M.',[],1);
    return
  end
  if ( a==1 )                                              % fastest mode
    Y = reshape(M*reshape(X,n,c),[],1);
    return
  end

  if ( strcmp(method,'auto') )
    method = defaultMethod;
  end
  if ( strcmp(method,'auto') )
    if ( hasPagemtimes )
      method = 'pagemtimes';
    elseif ( c<=a || a*n*c>=2.5e7 )                        % tuned parameter
      method = 'loop';
    else
      method = 'permute';
    end
  end

  switch method
    case 'pagemtimes'
      Y = pagemtimes(reshape(X,a,n,c),M.');                      % a x m x c

    case 'tensorprod'
      Y = permute(tensorprod(reshape(X,a,n,c),M,2,2),[1 3 2]);   % a x m x c

    case 'permute'
      Xp = reshape(permute(reshape(X,a,n,c),[2 1 3]),n,a*c);
      Y  = permute(reshape(M*Xp,m,a,c),[2 1 3]);

    case 'loop'
      X = reshape(X,a,n,c);
      Y = zeros(a,m,c);
      Mt = M.';
      for k=1:c
        Y(:,:,k) = X(:,:,k)*Mt;
      end

    otherwise
      error('kronModeProduct: unknown method ''%s''',method)
  end
  Y = Y(:);

end % function kronModeProduct
