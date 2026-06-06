% Description: This code will find the chordwise vorticity distribution of
% a thin flat airfoil for AoA of 2 and 5 degrees.
% Author: Matheus Rocha Carlos
% Email: ROCHACAM@my.erau.edu
% Class: AE307 - Section 1DB
% Date: 07/24/2025
% Worked With: N/a

%Iniciation
clear;
clc;
close ALL;

% Basic Flow conditions At ISA STD. Sea-Level
density = 1.225;
c = 1;
V = 1;
AoA = [2,5];
a = deg2rad(AoA);

%Calculate Large sample of Theta angles avoiding undefined solutions at
%theta = 0 and theta = pi and chord locations relation
theta = linspace(1e-3,pi-1e-3,1000);
x = (c/2)*(1-cos(theta));

% Calculation of Numerical Solution
figure; hold on;
for k = 1:length(a)
    aoa = a(k);
    gamma = 2*V*aoa*(1+cos(theta))./ sin(theta);
    dx = diff(x);
    G = trapz(x,gamma);
    CL = (1*V*G)/(0.5*1*V^2*c);
    fprintf('Alpha = %d deg\n', a(k));
    fprintf('  Numerical Cl = %.4f\n', CL);
    plot(x, gamma,'LineWidth', 2 , 'DisplayName', sprintf('\\alpha = %d°', AoA(k)));
    xlabel('x/c');
    ylabel('\gamma(x)');
    title('Vorticity Distribution Over Flat Plate Airfoil');
    legend show;
    axis([0 1 0 4])
    grid on;
end