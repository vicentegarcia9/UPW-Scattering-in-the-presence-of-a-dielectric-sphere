
%Starting with the series for J_s
Jotheta = - 1*cos(phi)/(eta0 * ka);
Jophi   = 1*sin(phi)/(eta0 * ka);

summandF = an .* Jhat_p - cn .* H2hat_p;
summandA = an .* Jhat   + bn .* H2hat;

CnF = summandF .* ones(1, numTheta);    % broadcast across theta
CnA = summandA .* ones(1, numTheta);   

SumJThetaF = 1j*sum(CnF .* Q, 1);    
SumJThetaA = sum(CnA .* S, 1);

SumJPhiF = 1j*sum(CnF .* S, 1);    
SumJPhiA = sum(CnA .* Q, 1);

Jtheta = Jotheta*(SumJThetaF + SumJThetaA);
Jphi = Jophi * (SumJPhiF + SumJPhiA);
J=Jtheta+Jphi;

%Starting the series for M_s
Motheta = -1*sin(phi)/ ka;
Mophi   = 1*cos(phi)/ ka;

summandA = an .* Jhat_p - bn .* H2hat_p;
summandF = an .* Jhat   + cn .* H2hat;

CnA = summandA .* ones(1, numTheta);   
CnF = summandF .* ones(1, numTheta);  % broadcast across theta

SumMThetaA = 1j*sum(CnA .* Q, 1);    
SumMThetaF = sum(CnF .* S, 1);

SumMPhiA = 1j*sum(CnA .* S, 1);    
SumMPhiF = sum(CnF .* Q, 1);

Mtheta = Motheta*(SumMThetaF + SumMThetaA);
Mphi = Mophi * (SumMPhiA - SumMPhiF);
M=Mtheta+Mphi;

%Plots
figure;
plot(theta*180/pi, abs(J), 'LineWidth', 1.5); grid on;
xlabel('\theta [degrees]'); ylabel('|J_s| [A/m^2]');
title(sprintf('|J_s|, ka=%.3g\\lambda, \\phi=0', ...
        ka));
xlim([0,180]);
set(gca,'XTick',0:30:180);
set(gca,'FontSize',13);

figure;
plot(theta*180/pi, angle(J), 'LineWidth', 1.5); grid on;
xlabel('\theta [degrees]'); ylabel('phase(J_s) [rad]');
title(sprintf('Phase|J_s|, ka=%.3g\\lambda, \\phi=0', ...
        ka));
xlim([0,180]);
set(gca,'XTick',0:30:180);
set(gca,'FontSize',13);

figure;
plot(theta*180/pi, abs(M), 'LineWidth', 1.5); grid on;
xlabel('\theta [degrees]'); ylabel('|M_s| [A/m^2]');
title(sprintf('|M_s|, ka=%.3g\\lambda, \\phi=0', ...
        ka));
xlim([0,180]);
set(gca,'XTick',0:30:180);
set(gca,'FontSize',13);

figure;
plot(theta*180/pi, angle(M), 'LineWidth', 1.5); grid on;
xlabel('\theta [degrees]'); ylabel('phase(M_s) [rad]');
title(sprintf(' Phase|M_s|, ka=%.3g\\lambda, \\phi=0', ...
        ka));
xlim([0,180]);
set(gca,'XTick',0:30:180);
set(gca,'FontSize',13);

  %Plots
% if(abs(sin(phi)) > 1e-3)
%     figure;
%     plot(theta*180/pi, abs(Jphi), 'LineWidth', 1.5); grid on;
%     xlabel('\theta [degrees]'); ylabel('|J_{\phi}(\theta)| [A/m^2]');
%     title(sprintf('|J_{\\phi}|, ka=%.3g\\lambda, \\phi=0', ...
%         ka));
%     xlim([0,180]);
%     set(gca,'XTick',0:30:180);
%    set(gca,'FontSize',13);
% 
%     figure;
%     plot(theta*180/pi, abs(Mphi), 'LineWidth', 1.5); grid on;
%     xlabel('\theta [degrees]'); ylabel('|M_{\phi}(\theta)| [A/m^2]');
%     title(sprintf('|M_{\\phi}|, ka=%.3g\\lambda, \\phi=0', ...
%         ka));
%     xlim([0,180]);
%     set(gca,'XTick',0:30:180);
%    set(gca,'FontSize',13);
% 
%     figure;
%     plot(theta*180/pi, angle(Jphi), 'LineWidth', 1.5); grid on;
%     xlabel('\theta [degrees]'); ylabel('phase(J_{\phi}) [rad]');
%     title(sprintf('|J_{\\phi}|, ka=%.3g\\lambda, \\phi=0', ...
%         ka));
%     xlim([0,180]);
%     set(gca,'XTick',0:30:180);
%    set(gca,'FontSize',13);
% 
%    figure;
%    plot(theta*180/pi, angle(Mphi), 'LineWidth', 1.5); grid on;
%     xlabel('\theta [degrees]'); ylabel('phase(M_{\phi}) [rad]');
%     title(sprintf('|M_{\\phi}|, ka=%.3g\\lambda, \\phi=0', ...
%         ka));
%     xlim([0,180]);
%     set(gca,'XTick',0:30:180);
%    set(gca,'FontSize',13);
% end
% 
% if(abs(cos(phi)) > 1e-3)
%     figure;
%     plot(theta*180/pi, abs(Jtheta), 'LineWidth', 1.5); grid on;
%     xlabel('\theta [degrees]'); ylabel('|J_{\theta}(\theta)| [A/m^2]');
%     title(sprintf('|J_{\\theta}|, ka=%.3g\\lambda, \\phi=0', ...
%         ka));
%     xlim([0,180])
%     set(gca,'XTick',0:30:180);
%     set(gca,'FontSize',13);
% 
%     figure
%     plot(theta*180/pi, angle(Jtheta), 'LineWidth', 1.5); grid on;
%     xlabel('\theta [degrees]'); ylabel('phase(J_{\theta}) [rad]');
%     title(sprintf('Phase(J_{\\theta}), ka=%.3g\\lambda, \\phi=0', ...
%         ka));
%     xlim([0,180])
%     set(gca,'XTick',0:30:180);
%     set(gca,'FontSize',13);
% 
%     figure;
%     plot(theta*180/pi, abs(Mtheta), 'LineWidth', 1.5); grid on;
%     xlabel('\theta [degrees]'); ylabel('|M_{\theta}(\theta)| [A/m^2]');
%     title(sprintf('|M_{\\theta}|, ka=%.3g\\lambda, \\phi=0', ...
%         ka));
%     xlim([0,180])
%     set(gca,'XTick',0:30:180);
%     set(gca,'FontSize',13);
% 
%     figure;
%     plot(theta*180/pi, angle(Mtheta), 'LineWidth', 1.5); grid on;
%     xlabel('\theta [degrees]'); ylabel('phase(M_{\theta}) [rad]');
%     title(sprintf('Phase(M_{\\theta}), ka=%.3g\\lambda, \\phi=0', ...
%         ka));
%     xlim([0,180])
%     set(gca,'XTick',0:30:180);
%     set(gca,'FontSize',13);
% end