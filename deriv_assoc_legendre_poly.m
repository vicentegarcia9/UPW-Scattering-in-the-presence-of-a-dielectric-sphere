%===============================================================================
% FILE       : deriv_assoc_legendre_poly.m
% CREATED ON : 2009-10-02
% BY         : John Calvin Young
% COMMENT    : Octave script to compute the associated Legendre
%              polynomials and its derivitave of the first kind P_n^m of order m and degree n.
%              Based on Jin, "Computation of Special Functions", Chpater 4.
% INTERFACE  : x - argument (real)
%              m - order (integer)
%              n - degree (integer)
%              RETURNS two 2D arrays p = P_n^m(x) and dp = d/dx P_n^m(x)
%                          the columns are from 0 to n
%                          the rows    are from 0 to m
%===============================================================================
function [dp,p] = deriv_assoc_legendre_poly(x,m,n)

  if(nargin ~= 3)
    usage('[dp,p] = deriv_assoc_legendre_poly(x,m,n)');
  end

  if( m < 0 || n < 0 )
    usage('m,n must be >= 0');
  end

  if ( imag(x) ~= 0 )
    usage('Complex arguments are not supported.');
  end

  p = assoc_legendre_poly(x,m,n);

  dp = zeros(m+1,n+1);

  if ( abs(x) == 1.0 )
     N0 = 0:n;
     N1 = 1:n+1;
     xi = x.^(N1);
     dp(1,N1) = 0.5 .* N0 .* ( N0 + 1.0 ) .* xi;

     if ( m > 0 )
        xj = x.^(N0);
        dp(2,2:n+1) = 1e300 .* xj(2:n+1);
        
        N2 = 2:n;
        if ( m >= 2 ) 
           dp(2+1,3:n+1) = -0.25.*(N2+2.0).*(N2+1.0).*N2.*(N2-1.0).*xi(3:n+1);
        end
     end
  else
     ls = 1.0;
     if ( abs(x) > 1.0 ) 
        ls = -1.0;
     end
     xs = ls*(1.0-x*x);
     xq = sqrt(xs);

     for jj = 1:n
        dp(1,jj+1) = ls*jj*(p(1,jj)-x*p(1,jj+1))/xs;
     end

     for ii = 1:m
        for jj = ii:n
           dp(ii+1,jj+1) = ls * ii * x * p(ii+1,jj+1)/xs + (jj+ii)*(jj-ii+1.0)/xq*p(ii,jj+1);
        end
     end

  end
  
