function [h2, h2_p] = schelkunoff_h2_p(n, x)
% SCHELKUNOFF_H2_P  Riccati–spherical Hankel (2nd kind) and its derivative
% using half-integer ordinary Hankel via BESSELH.
%
%   [H2, H2_P] = SCHELKUNOFF_H2_P(N, X)
%     H2(l+1,k)   = \hat{h}^{(2)}_l(x(k)) = sqrt(pi*x/2)*H^{(2)}_{l+1/2}(x(k))
%     H2_P(l+1,k) = d/dx \hat{h}^{(2)}_l(x(k))
%
% Inputs:
%   n  - nonnegative integer (maximum order)
%   x  - scalar or vector (real or complex). Note: x=0 is singular.
%
% Notes:
%   - Builds H2 from BESSELH(nu,2,x) with nu = l + 1/2.
%   - Uses Riccati derivative recurrence for H2'.
%   - For l=0, uses analytic seed: \hat{h}^{(2)}_0 = sin x + i cos x,
%     d/dx \hat{h}^{(2)}_0 = cos x - i sin x.

arguments
    n (1,1) {mustBeNonnegative, mustBeInteger}
    x {mustBeVector}
end

x  = x(:).';                 % row vector for broadcasting
nx = numel(x);

if any(x == 0)
    error('x = 0 is singular for Hankel/Neumann functions.');
end

h2   = complex(zeros(n+1, nx, 'like', x));
h2_p = complex(zeros(n+1, nx, 'like', x));

% ---------- Build \hat{h}^{(2)}_l via ordinary Hankel H^{(2)}_{l+1/2} ----------
% \hat{h}^{(2)}_l(x) = sqrt(pi*x/2) * H^{(2)}_{l+1/2}(x)
sx = sqrt(pi*x/2);
for ell = 0:n
    nu = ell + 0.5;
    Hnu = besselh(nu, 2, x);           % ordinary Hankel of order nu = ell+1/2
    h2(ell+1, :) = sx .* Hnu;
end

% ---------- Derivatives: Riccati derivative recurrence ----------
% l = 0 seed (analytic): \hat{h}^{(2)}_0 = sin x + i cos x
h2_p(1, :) = cos(x) - 1i*sin(x);

% l >= 1: \hat{h}'_l = \hat{h}_{l-1} - (l/x)\hat{h}_l
for ell = 1:n
    h2_p(ell+1, :) = h2(ell, :) - (ell ./ x) .* h2(ell+1, :);
end

end
