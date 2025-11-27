%% 1-Field Model
set(0,'defaultfigurecolor',[1 1 1]) % White boarder around plot
set(0,'defaultAxesFontSize',16) % Bigger fonts
set(0,'defaultfigureposition',[0 0 800 350]) % Wide plots publish better.
format compact % Compact output
clear; close all; clc; % Clean up workspace


%% Fast Parameter Exploration
n = 1;
Lambda = -2; % V(0)
gamma = 1; % lambda(0)
rho0 = 1000; % rho(0)
a_i = 1; % inital scale factor
pphi_i = 0.01; % canonical phi momentum
phi_i = 0; % scalar field



alpha = linspace(0,1,20);
beta = linspace(0,1,20);

POIArray = zeros(numel(alpha),numel(beta)); % Initialize array
tic
parfor k = 1:numel(alpha)
    col = zeros(1, numel(beta));
    % col4 = zeros(1,numel(beta));
    for j = 1:numel(beta)
        [t,data1,POI] = Simulator_mex(alpha(k),beta(j),pphi_i,phi_i,a_i,Lambda,gamma,rho0);
        col(j) = POI;     
    end
    POIArray(k,:) = col;
 
end
numel(POIArray)
toc
%% 

figure(10)
s = pcolor(beta,alpha,POIArray);
s.LineWidth = 0.1;
axis square
c = colorbar;
c.Label.String = 'ln(a/a_{i})';
xlabel('\beta')
ylabel('\alpha')
title("\Lambda = " + num2str(Lambda) + ", \rho_{0} = " + num2str(rho0))





