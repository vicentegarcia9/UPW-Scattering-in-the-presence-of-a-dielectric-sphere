%Vicente Garcia - Project 3
close all; clear all; clc;

% Parameters
a_lambda = 1;   % sphere. radius in wavelengths (a/λ)
epsilond = 4;
numTheta = 721;          
phi = pi/2; 

%Constants 
eta0 = 376.730313;        
etad = eta0/sqrt(epsilond);
lambda = 1;               
k = 2*pi/lambda;          
a = a_lambda*lambda;      
ka = k*a;
kd = k*sqrt(epsilond);
kda = kd*a;

Nmax = ceil(2*k*a);
if(Nmax < 10)
    Nmax = 10;
end

%Schelkunoff Spherical Bessel Functions computed from functions provided
% Exterior to the sphere:
[H2hat, H2hat_p] = schelkunoff_h2_p(Nmax, ka);
Jhat = real(H2hat);
Jhat_p = real(H2hat_p);

% Interior to the sphere:
[H2hatd, H2hatd_p] = schelkunoff_h2_p(Nmax, kda);
Jhatd = real(H2hatd);
Jhatd_p = real(H2hatd_p);

% Constant coefficients an, bn, cn
nv = (1:Nmax)';
an = zeros(Nmax+1,1);
an(2:Nmax+1) = 1j.^(-nv) .* (2*nv+1) ./ (nv .* (nv+1));

bn = -an .*(eta0*Jhatd.*Jhat_p  - etad*Jhatd_p.*Jhat) ./ ...
            (etad*Jhatd_p.*H2hat - eta0*Jhatd.*H2hat_p);
cn = -an .*(eta0*Jhatd_p.*Jhat  - etad*Jhatd.*Jhat_p) ./ ...
            (etad*Jhatd.*H2hat_p - eta0*Jhatd_p.*H2hat);

theta = linspace(0, pi, numTheta); 

%RCS 
RCS;

%Surface Current Densities
SurfaceCurrents;