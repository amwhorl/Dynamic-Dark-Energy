%% 1-Field Model
set(0,'defaultfigurecolor',[1 1 1]) % White boarder around plot
set(0,'defaultAxesFontSize',16) % Bigger fonts
set(0,'defaultfigureposition',[0 0 800 350]) % Wide plots publish better.
format compact % Compact output
clear; close all; clc; % Clean up workspace

%% EOM
a = -0.1;
b = 0.1;
Lambda = 10; % Larger Lambda = more bounces
lambda = @(phi) exp(phi*b) ;
lambdaprime = @(phi) b*exp(phi*b);
V = @(phi) a*phi-Lambda;
Vprime = @(phi) a;
n = 1;
w = 0; % pressure density relationship
rho0 = 10;
a_i = 1; % scale factor



Hdot = @(gamma,phi,H,a) -n*gamma*H^2 - 4*pi*n/3*(lambda(phi)*gamma^2 ...
     - 2*V(phi)*gamma - 3*lambda(phi)) ...
     - 4*pi*n/3*gamma*(rho0*(a/a_i)^(-3*(1+w)) + 3*w*rho0*(a/a_i)^(-3*(1+w)));
adot = @(gamma,H,a) a*n*gamma*H;
phidot = @(pphi,a) -n*pphi/a^3;
pphidot = @(gamma,phi,a) n*a^3*(-1*(lambdaprime(phi)/2)*(gamma^2+1) ...
    - gamma*(Vprime(phi)));
gammadot = @(pphi,gamma,phi,H,a) n*(pphi/(lambda(phi)*a^3)*(lambdaprime(phi)*gamma + Vprime(phi))...
    +3*H*(1-gamma^2));

%% Fast Parameter Exploration
n = 1;
Lambda = 10; % Larger Lambda = more bounces
rho0 = 10;
a_i = 1; % scale factor
pphi_i = 0.01; % canonical phi momentum
phi_i = 0; % scalar field
H_i = 1; % hubble rate

zCross = @(v) find(v.*circshift(v,-1) <=0); % finds the point where v crosses zero
% circshift circularlay shifts v by -1, which is then multipled by v to
% find if the function corsses zero between those two points.

alpha = linspace(-10,10,50);
beta = linspace(-10,10,50);

POIArray = zeros(numel(alpha),numel(beta)); % Initialize array
tic
parfor k = 1:numel(alpha)
    col = zeros(1, numel(beta));
    col2 = zeros(1, numel(beta));
    col3 = zeros(1, numel(beta));
    col4 = zeros(1,numel(beta));
    for j = 1:numel(beta)
        % Simulator
        [t,data1] = Simulator_mex(alpha(k),beta(j),pphi_i,phi_i,H_i,a_i,Lambda,rho0);
        minimas = islocalmin(data1(:,4));
        % 2 different figures of merit
        i = find(minimas);
        POI = interp1(t,data1(:,4),t(i(end))); % Finds H at t_finalBounce
        aAtPOI = interp1(t,log(data1(:,5)),t(i(end)))
        col2(j) = aAtPOI;
        col(j) = POI;

        rho = rho0*(data1(:,5)/a_i).^(-3*(1+w));
        addot = (rho -2*V(data1(:,3)) + lambda(data1(:,3)).*data1(:,2) - ...
        3*lambda(data1(:,3))./data1(:,2)).*data1(:,2).^2;
        izero = zCross(addot);
        if addot(end)*addot(1) <=0 % ensures that the endpoint in addot isn't considered
            izero = izero(end-1);
        else
            izero = izero(end);
        end
        col3(j) = log(data1(izero,5));


        K = (data1(end,5)^2)*((8*pi/3)*(lambda(data1(end,3))*data1(end,2) ...
            + V(data1(end,3)) + rho(end))-data1(end,4)^2);
        K_i = (data1(1,5)^2).*((8*pi/3)*(lambda(data1(1,3))*data1(1,2) + V(data1(1,3)) + rho0)-data1(1,4)^2);
        constraint = (K-K_i)/data1(end,5)^2;
        col4(j) = constraint;


     
    end
    POIArray(k,:) = col;
    aAtPOIArray(k,:) = col2;
    POI2Array(k,:) = col3;
    kArray(k,:) = col4;
end
numel(POIArray)
toc
%% 

figure(9)
s = pcolor(beta,alpha,POI2Array);
s.LineWidth = 0.1;
axis square
c = colorbar;
c.Label.String = 'a';
xlabel('\beta')
ylabel('\alpha')
title("$\ddot{a}$ from Density, $\Lambda = $" + num2str(Lambda) + ...
    ", $H_{i} =$ " + num2str(H_i),'Interpreter','latex')

figure(10)
s = pcolor(beta,alpha,aAtPOIArray);
s.LineWidth = 0.1;
axis square
c = colorbar;
c.Label.String = 'a';
xlabel('\beta')
ylabel('\alpha')
title("$\ddot{a}$ from H Plot, $\Lambda = $" + num2str(Lambda) + ...
    ", $H_{i} =$ " + num2str(H_i),'Interpreter','latex')





