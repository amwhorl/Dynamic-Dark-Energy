%% 1-Field Model
set(0,'defaultfigurecolor',[1 1 1]) % White boarder around plot
set(0,'defaultAxesFontSize',16) % Bigger fonts
set(0,'defaultfigureposition',[0 0 800 350]) % Wide plots publish better.
format compact % Compact output
clear; close all; clc; % Clean up workspace
%% EOM

b = -2.16683; 
a = 11;
Lambda =0.8; % Larger Lambda = more bounces
lambda = @(phi) exp(phi*b) ;
lambdaprime = @(phi) b*exp(phi*b);
V = @(phi) a*phi+Lambda;
Vprime = @(phi) a;
n = 1;
w = 0;
rho0 = 1000;
a_i = 1; % scale factor
pphi_i = 0.01; % canonical phi momentum
phi_i = 0; % scalar field
H_i = -sqrt(8*pi/3*(lambda(phi_i) + V(phi_i) + rho0)); % hubble rate

gamma_i = 1*sqrt(1-pphi_i^2/(lambda(phi_i)*a_i^6)); % relation between einstein and casual frame lapse


Hdot = @(gamma,phi,H,a) -n*gamma*H^2 - 4*pi*n/3*(lambda(phi)*gamma^2 ...
     - 2*V(phi)*gamma - 3*lambda(phi)) ...
     - 4*pi*n/3*gamma*(rho0*(a/a_i)^(-3*(1+w)) + 3*w*rho0*(a/a_i)^(-3*(1+w)));
adot = @(gamma,H,a) a*n*gamma*H;
phidot = @(pphi,a) -n*pphi/a^3;
pphidot = @(gamma,phi,a) n*a^3*(-1*(lambdaprime(phi)/2)*(gamma^2+1) ...
    - gamma*(Vprime(phi)));
gammadot = @(pphi,gamma,phi,H,a) n*(pphi/(lambda(phi)*a^3)*(lambdaprime(phi)*gamma + Vprime(phi))...
    +3*H*(1-gamma^2));


%% ODE Solver
odes = @(t,vals)[pphidot(vals(2),vals(3),vals(5)); ...
    gammadot(vals(1),vals(2),vals(3),vals(4),vals(5));phidot(vals(1),vals(5));...
    Hdot(vals(2),vals(3),vals(4),vals(5));adot(vals(2),vals(4),vals(5))];
tspan = [0 50];
ic = [pphi_i;gamma_i;phi_i;H_i;a_i];
opts = odeset(AbsTol=1E-8,RelTol=1E-8);
[t,data] = ode45(odes,tspan,ic,opts);

rho = rho0*(data(:,5)/a_i).^(-3*(1+w));


% Plots

figure(1) % phi and p_phi plots
subplot(1,2,1)
plot(t,data(:,1))
xlabel('t')
ylabel('P_{\phi}')
subplot(1,2,2)
plot(t,data(:,3))
xlabel('t')
ylabel('\phi')

figure(2) % H and a plots
plot(t,data(:,2))
xlabel('t')
ylabel('\gamma')

figure(3)
subplot(1,2,1)
plot(t,(data(:,4)),'b-')
xlabel('t')
ylabel('H')

subplot(1,2,2)
plot(t,log(data(:,5)),'b-')
addot_N = -4*pi/3 * (-2*V(data(:,3)) + -2*lambda(data(:,3)) + rho);
if sum(addot_N>0)>0
    zeroCheck = addot_N.*circshift(addot_N,-1);
    index1 = find(zeroCheck<0);
    POI = log(data(index1(1),5));
    tPOI = t(index1(1));
else
    tPOI = NaN;
    POI = NaN;
end

hold on
plot(tPOI,POI,'r*')
hold off
xlabel('t')
ylabel('ln(a)')
title("\alpha = " + num2str(a) + " \beta = " + num2str(b) + " \Lambda = " + num2str(Lambda))
axis([-1 50 -2 10])


%% Constraint Equations

gamma_f = sqrt(1-data(end,1)^2/(lambda(data(end,3))*data(end,5)^6))
gamma_data = data(end,2)
% gamma restraint equation, the calculated version of gamma should euqal
% the final value spit out by ode45

k = (data(:,5).^2).*((8*pi/3)*(lambda(data(:,3)).*data(:,2) + V(data(:,3)) + rho)-data(:,4).^2);

k_i = (data(1,5).^2).*((8*pi/3)*(lambda(data(1,3)).*data(1,2) + V(data(1,3)) + rho0)-data(1,4).^2);
% curvature constarint equation

constraint = (k-k_i)./data(:,5).^2;

figure(4) % Constraint Plots
subplot(1,2,1)
plot(t,(k))
xlabel('t')
ylabel('ln(|k|)')
subplot(1,2,2)
plot(t,constraint)
xlabel('t')
ylabel('(k-k_{i})/a^{2}')
% axis([0 1 -1 1])




%% Parameter Exploration
b = linspace(-0.01,0.01,4);
a = linspace(-0.01,0.01,4);
POIArray = zeros(numel(a),numel(b)); % Initialize array
kArray = zeros(numel(a),numel(b)); % Initialize array
X = 10;
for ii = 1:numel(a)
    for jj = 1:numel(b)
        lambda = @(phi) exp(phi*b(jj)) ;
        lambdaprime = @(phi) b(jj)*exp(phi*b(jj));
        V = @(phi) a(ii)*phi+Lambda;
        Vprime = @(phi) a(ii);
        gamma_i = 1*sqrt(1-pphi_i^2/(lambda(phi_i)*a_i^6));
        H_i = -sqrt(8*pi/3*(lambda(phi_i) + V(phi_i) + rho0)); % hubble rate

        Hdot = @(gamma,phi,H,a) -n*gamma*H^2 - 4*pi*n/3*(lambda(phi)*gamma^2 ...
        - 2*V(phi)*gamma - 3*lambda(phi)) ...
        - 4*pi*n/3*gamma*(rho0*(a/a_i)^(-3*(1+w)) + 3*w*rho0*(a/a_i)^(-3*(1+w)));

        adot = @(gamma,H,a) a*n*gamma*H;

        phidot = @(pphi,a) -n*pphi/a^3;

        pphidot = @(gamma,phi,a) n*a^3*(-1*(lambdaprime(phi)/2)*(gamma^2+1) ...
        - gamma*(Vprime(phi)));

        gammadot = @(pphi,gamma,phi,H,a) n*(pphi/(lambda(phi)*a^3)*(lambdaprime(phi)*gamma + Vprime(phi))...
        +3*H*(1-gamma^2));

        odes = @(t,vals)[pphidot(vals(2),vals(3),vals(5)); ...
        gammadot(vals(1),vals(2),vals(3),vals(4),vals(5));phidot(vals(1),vals(5));...
        Hdot(vals(2),vals(3),vals(4),vals(5));adot(vals(2),vals(4),vals(5))];
        tspan = [0 100];
        ic = [pphi_i;gamma_i;phi_i;H_i;a_i];
        opts = odeset(AbsTol=1E-10,RelTol=1E-10);
        [t,data1] = ode45(odes,tspan,ic,opts);
        
        rho = rho0*(data1(:,5)/a_i).^(-3*(1+w));
        addot_N = -4*pi/3 * (-2*V(data1(:,3)) + -2*lambda(data1(:,3)) + rho);
        index1 = find(abs(addot_N)<10);
        tPOI = interp1(addot_N(index1),t(index1),0);
        POI = interp1(t,log(data1(:,5)),tPOI);
        POIArray(ii,jj) = POI;

        disp([ii jj]) % keeps track of iteration
    end
end

%% 

figure(20)
pcolor(a,b,POIArray);
c = colorbar;
c.Label.String = 'H';
xlabel('a')
ylabel('b')
title('H at t_{f} + 2 | \Lambda = 1')


%% addot graph

figure(22)
plot(tPOI,0,'r*')
hold on
plot(t,unique(addot_N),'k-')
hold off
xlabel('t')
ylabel('$\frac{\ddot{a}}{a}$','Interpreter','latex')
legend('Zero Point','$\frac{\ddot{a}}{a}$','Interpreter','latex')
% title('Finding Zeros in $\ddot{a}$','Interpreter','latex')
% hold off


