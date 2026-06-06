% Description: This code will use the Mfoil panel method to find the CL vs
% AoA of a NACA 1410 and NACA 0010 airfoils. Also it plots the drag polar
% of both airfoils, and compares it to thin airfoil theory results.
% Author: Matheus Rocha Carlos
% Email: ROCHACAM@my.erau.edu
% Class: AE307 - Section 1DB
% Date: 07/31/2025
% Worked With: N/a

% Iniciation
clear;
clc;
close ALL;
database = readcell('ASSIGNMENT MFOIL ABBOT&D DATA.xlsx');
X_loc_aoaXcl = database(2:159,1);
Y_loc_aoaXcl = database(2:159,2);
X_loc_polar = database(2:end,3);
Y_loc_polar = database(2:end,4);

%NACA 1410 Airfoil
run("mfoil.m");
alpha_current = -5; % Starting alpha value
alpha_current_tat = -5; % Starting alpha tat value
alpha_zl = -1.09; % AoA of Zero Lift found
alpha_max = 10;    % Maximum alpha value cl
alpha_max_polar = 22; %Post Stall Regime AoA
alpha_step = 1;    % Increment for AoA
alpha_step_polar = 0.5; % Increment for Polar AoA
naca1410_aoa = [];
naca1410_aoa_polar = [];
naca1410_aoa_tat = [];
naca1410_cl = [];
naca1410_cl_tat = [];
naca1410_cl_polar = [];
naca1410_cd_polar = [];
naca1410_cd_polar_stall = [];
naca1410_cl_polar_stall = [];

M = mfoil('naca','1410','npanel',200);
while alpha_current <= alpha_max % While loop for Cl vs AoA iteration
    fprintf('Executing: M.setoper(''alpha'', %g, ''Re'', 3e6)\n', alpha_current);
    M.setoper('alpha', alpha_current, 'Re', 3*10^6);
    M.solve
    naca1410_cl_current = M.post.cl;
    waitfor(50)
    naca1410_aoa = [naca1410_aoa, alpha_current];
    alpha_current = alpha_current + alpha_step;
    naca1410_cl = [naca1410_cl, naca1410_cl_current];
end

while alpha_current_tat <= alpha_max % While loop for Cl vs AoA iteration Thin Airfoil Theory
    fprintf('Executing: Thin Symetrical Airfoil Theory for alpha = %g \n', alpha_current_tat);
    naca1410_cl_current_tat = ((2*pi*alpha_current_tat)-alpha_zl)*0.1;
    naca1410_aoa_tat = [naca1410_aoa_tat, alpha_current_tat];
    alpha_current_tat = alpha_current_tat + alpha_step;
    naca1410_cl_tat = [naca1410_cl_tat, naca1410_cl_current_tat];
end

M = mfoil('naca','1410','npanel',200);
while alpha_zl <= alpha_max_polar % While loop for Drag Polar
    fprintf('Executing: M.setoper(''alpha'', %g, ''Re'', 3e6)\n', alpha_zl);
    M.setoper('alpha', alpha_zl, 'Re', 3*10^6);
    M.solve
        naca1410_cl_current_zl = M.post.cl;
        naca1410_cd_current_zl = M.post.cd;
        waitfor(50)
        naca1410_aoa_polar = [naca1410_aoa_polar, alpha_zl];
        alpha_zl = alpha_zl + alpha_step_polar;
        if  alpha_zl >= 17
        naca1410_cl_polar_stall = [naca1410_cl_polar_stall, naca1410_cl_current_zl];
        naca1410_cd_polar_stall = [naca1410_cd_polar_stall, naca1410_cd_current_zl];
        elseif alpha_zl <= 17
        naca1410_cl_polar = [naca1410_cl_polar, naca1410_cl_current_zl];
        naca1410_cd_polar = [naca1410_cd_polar, naca1410_cd_current_zl];
        end
end

figure
subplot(4,1,1)
plot(naca1410_aoa, naca1410_cl, naca1410_aoa_tat, naca1410_cl_tat,'-o', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'b')
xlabel('Angle of Attack (alpha, degrees)')
ylabel('Coefficient of Lift')
legend('Numerical Method Data','Thin Airfoil Theory Data')
title('NACA 1410 Airfoil Coefficient of Lift vs. Angle of Attack')
grid on
axis([-20 25 -5 8])
hold on
subplot(4,1,3)
plot(naca1410_cl_polar,naca1410_cd_polar,naca1410_cl_polar_stall,naca1410_cd_polar_stall,'LineWidth', 1.5,'MarkerSize', 6) 
xlabel('Coefficient of Drag')
ylabel('Coefficient of Lift')
title('NACA 1410 Airfoil Drag Polar Plot')
legend('Pre-Stall Regime','Post-Stall Regime')
grid on
axis([-1.25 1.8 0 0.2])
hold on
subplot(4,1,2)
scatter(cell2mat(X_loc_aoaXcl), cell2mat(Y_loc_aoaXcl),'LineWidth', 1.5)
xlabel('Angle of Attack (alpha, degrees)')
ylabel('Coefficient of Lift')
title('NACA 1410 Airfoil Abbot & Doenhoff Coefficient of Lift VS AoA Experimental Data')
grid on
axis([-20 25 -5 8])
subplot(4,1,4)
scatter(cell2mat(X_loc_polar), cell2mat(Y_loc_polar),'LineWidth', 1.5)
xlabel('Coefficient of Lift')
ylabel('Coefficient of Drag')
title('NACA 1410 Airfoil Abbot & Doenhoff Drag Polar Experimental Data')
axis([-1.25 1.8 0 0.2])
grid on

%% NACA 0010 Airfoil CL

% Iniciation
clear;
clc;
close ALL;

% Setting Variables
run("mfoil.m");
alpha_current = -5; % Starting alpha value
alpha_current_tat = -5; % Starting alpha tat value
alpha_zl = 0; % AoA of Zero Lift found
alpha_max = 10;    % Maximum alpha value cl
alpha_max_polar = 22; %Post Stall Regime AoA
alpha_step = 1;    % Increment for AoA
alpha_step_polar = 0.5; % Increment for Polar AoA
naca0010_aoa = [];
naca0010_aoa_tat = [];
naca0010_aoa_polar = [];
naca0010_cl = [];
naca0010_cl_tat = [];
naca0010_cl_polar = [];
naca0010_cd_polar = [];
naca0010_cd_polar_stall = [];
naca0010_cl_polar_stall = [];

M = mfoil('naca','0010','npanel',200);
while alpha_current <= alpha_max % While loop for Cl vs AoA iteration
    fprintf('Executing: M.setoper(''alpha'', %g, ''Re'', 3e6)\n', alpha_current);
    M.setoper('alpha', alpha_current, 'Re', 3*10^6);
    M.solve
    naca0010_cl_current = M.post.cl;
    waitfor(50)
    naca0010_aoa = [naca0010_aoa, alpha_current];
    alpha_current = alpha_current + alpha_step;
    naca0010_cl = [naca0010_cl, naca0010_cl_current];
end

while alpha_current_tat <= alpha_max % While loop for Cl vs AoA iteration Thin Airfoil Theory
    fprintf('Executing: Thin Symetrical Airfoil Theory for alpha = %g \n', alpha_current_tat);
    naca0010_cl_current_tat = 2*pi*alpha_current_tat*0.1;
    naca0010_aoa_tat = [naca0010_aoa_tat, alpha_current_tat];
    alpha_current_tat = alpha_current_tat + alpha_step;
    naca0010_cl_tat = [naca0010_cl_tat, naca0010_cl_current_tat];
end

M = mfoil('naca','0010','npanel',200);
while alpha_zl <= alpha_max_polar % While loop for Drag Polar
    fprintf('Executing: M.setoper(''alpha'', %g, ''Re'', 3e6)\n', alpha_zl);
    M.setoper('alpha', alpha_zl, 'Re', 3*10^6);
    M.solve
        naca0010_cl_current_zl = M.post.cl;
        naca0010_cd_current_zl = M.post.cd;
        waitfor(50)
        naca0010_aoa_polar = [naca0010_aoa_polar, alpha_zl];
        alpha_zl = alpha_zl + alpha_step_polar;
        if  alpha_zl >= 18
        naca0010_cl_polar_stall = [naca0010_cl_polar_stall, naca0010_cl_current_zl];
        naca0010_cd_polar_stall = [naca0010_cd_polar_stall, naca0010_cd_current_zl];
        elseif alpha_zl <= 18
        naca0010_cl_polar = [naca0010_cl_polar, naca0010_cl_current_zl];
        naca0010_cd_polar = [naca0010_cd_polar, naca0010_cd_current_zl];
        end
end

figure
subplot(2,1,1)
plot(naca0010_aoa, naca0010_cl,naca0010_aoa_tat, naca0010_cl_tat, '-o', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'b')
xlabel('Angle of Attack (alpha, degrees)')
ylabel('Coefficient of Lift')
axis([-20 25 -5 8])
title('NACA 0010 Airfoil Coefficient of Lift vs. Angle of Attack')
legend('Numerical Method Data','Thin Airfoil Theory Data')
grid on
hold on
subplot(2,1,2)
plot(naca0010_cl_polar,naca0010_cd_polar,naca0010_cl_polar_stall,naca0010_cd_polar_stall,'LineWidth', 1.5,'MarkerSize', 6) 
xlabel('Coefficient of Drag')
ylabel('Coefficient of Lift')
title('NACA 0010 Airfoil Drag Polar Plot')
legend('Pre-Stall Regime','Post-Stall Regime')
grid on
hold on


