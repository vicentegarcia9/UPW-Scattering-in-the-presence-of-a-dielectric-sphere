function [S, Q] = pn1_combos(n, theta)
% Computes:
%   S(l+1,:) = sin(theta) * d/dx[P_l^1(cos theta)]
%   Q(l+1,:) = P_l^1(cos(theta)) / sin(theta)
% for l = 0..n, vector theta.

    x = cos(theta(:).');            % row vector
    st = sin(theta);

    [Pn1, dPn1] = legendre_P_and_dP(n, x);
    
    Q = Pn1 ./ st;
    
    S = st .* dPn1;

    if(theta(1) == 0)
        nv = (0:n)';
        Q(:,1) = -nv .* (nv+1) / 2;
        S(:,1) = -Q(:,1);
    end
    if(theta(end) == pi)
        nv = (0:n)';
        Q(:,end) = (-1).^nv .* nv .* (nv+1) / 2;
        S(:,end) = Q(:,end);
    end

end


    
function [P, dP] = legendre_P_and_dP(N, x)
    % Unnormalized P_l(x) and P_l'(x) for l=0..N, no division by (1-x^2)
    x = x(:).';
    numX = length(x);
    P = zeros(N+1,numX);
    dP = zeros(N+1,numX);

    for i = 1:numX
        [dp_,p_] = deriv_assoc_legendre_poly(x(i),2,N);
        P(:,i) = p_(2,:)';
        dP(:,i) = dp_(2,:)';
    end
end
