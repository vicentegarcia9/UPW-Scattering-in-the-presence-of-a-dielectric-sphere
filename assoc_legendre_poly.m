%===============================================================================
% FILE       : assoc_legendre_poly.m
% CREATED ON : 2009-10-02
% BY         : John Calvin Young
% COMMENT    : Octave script to compute the associated Legendre
%              polynomial of the first kind P_n^m of order m and degree n.
%              Based on Jin, "Computation of Special Functions", Chpater 4.
% INTERFACE  : x - argument (real)
%              m - order (integer)
%              n - degree (integer)
%              RETURNS a 2D array P_n^m(x) where the columns are from 0 to n
%                                            and the rows    are from 0 to m
%===============================================================================
function p = assoc_legendre_poly(x,m,n)

  if(nargin ~= 3)
    usage('assoc_legendre_poly(x,m,n)');
  end

  if( m < 0 || n < 0 )
    usage('m,n must be >= 0');
  end

  if ( imag(x) ~= 0 )
    usage('Complex arguments are not supported.0');
  end

  p = zeros(m+1,n+1);

  p(1,1) = 1.0;
  if ( abs(x) == 1.0 )
     for nn = 1:n
        p(1,nn+1) = x^nn;
     end
  else
     ls = 1.0;
     if ( abs(x) > 1.0 ) 
        ls = -1.0;
     end
     xs = ls*(1.0-x*x);
     xq = sqrt(xs);

     for mm = 1:min(m,n)
        p(mm+1,mm+1) = -ls*(2.0*mm-1.0)*xq*p(mm,mm);
     end
     for mm = 0:min(m,n-1)
        p(mm+1,mm+2) = (2.0*mm+1.0)*x*p(mm+1,mm+1);
     end
     for mm = 0:m
        for nn = mm+2:n
           p(mm+1,nn+1) = ( (2.0*nn-1.0)*x*p(mm+1,nn) - (mm+nn-1.0)*p(mm+1,nn-1) ) / (nn-mm);
        end
     end

  end
  
