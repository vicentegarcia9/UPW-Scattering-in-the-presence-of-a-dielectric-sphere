%Radar Cross Section
% S and Q arrays (dimension (Nmax+1 x numTheta)):
[S, Q] = pn1_combos(Nmax, theta);

nr = (0:Nmax)';
jn = 1j.^(nr);
summand_b = jn .* bn;
summand_c = jn .* cn;

Cn_b = summand_b .* ones(1, numTheta);    % broadcast across theta
Cn_c = summand_c .* ones(1, numTheta);   
 
SumJThetaA = sum(Cn_b .* S, 1);
SumJThetaF = -sum(Cn_c .* Q, 1);   
   
SumJPhiA = sum(Cn_b .* Q, 1);
SumJPhiF = -sum(Cn_c .* S, 1); 

Btheta2 = abs(SumJThetaA + SumJThetaF).^2;
Bphi2 = abs(SumJPhiA + SumJPhiF).^2;

sigma = 4*pi/k^2*(cos(phi)^2*Btheta2 + sin(phi)^2*Bphi2);
sigmadB = 10*log10(sigma);

figure;
thetad = theta*180/pi;
plot(thetad, sigmadB, 'LineWidth', 1.5); grid on;
xlabel('\theta');
xlim([0,180])
ylabel('|\sigma(\theta)| [dB-m^2]');
title(sprintf('RCS, \\epsilon_r=%.3g, ka=%.3g\\lambda', ...
    epsilond, ka));
set(gca,'FontSize',13)
set(gca,'XTick',0:30:180);