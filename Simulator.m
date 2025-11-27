function [t,data1,POI] = Simulator(alpha, beta, pphi_i, phi_i, a_i, Lambda, gamma, rho0)
    n=1;

    function wDynamic = w(H)
        if H < 0
            wDynamic = 1;
        else
            wDynamic = 0;
        end
    end

    lambda = @(phi) beta*phi + gamma;
    lambdaprime = @(phi) beta;
    V = @(phi) alpha*phi+Lambda;
    Vprime = @(phi) alpha;
    gamma_i = 1*sqrt(1-pphi_i^2/(lambda(phi_i)*a_i^6)); % relation between einstein and casual frame lapse
    H_i = -sqrt(8*pi/3*(lambda(phi_i) + V(phi_i) + rho0));
    
    Hdot = @(gamma,phi,H,a,rho) -n*gamma*H^2 - 4*pi*n/3*(lambda(phi)*gamma^2 ...
        - 2*V(phi)*gamma - 3*lambda(phi)) ...
        - 4*pi*n/3*gamma*(rho + 3*w(H)*rho);
    
    adot = @(gamma,H,a) a*n*gamma*H;
    
    phidot = @(pphi,a) -n*pphi/a^3;
    
    pphidot = @(gamma,phi,a) n*a^3*(-1*(lambdaprime(phi)/2)*(gamma^2+1) ...
        - gamma*(Vprime(phi)));
    
    gammadot = @(pphi,gamma,phi,H,a) n*(pphi/(lambda(phi)*a^3)*(lambdaprime(phi)*gamma + Vprime(phi))...
        +3*H*(1-gamma^2));

    rhodot = @(gamma,H,rho) -3*n*gamma*H*(1 + w(H))*rho;
    
    odes = @(t,vals)[pphidot(vals(2),vals(3),vals(5)); ...
        gammadot(vals(1),vals(2),vals(3),vals(4),vals(5));phidot(vals(1),vals(5));...
        Hdot(vals(2),vals(3),vals(4),vals(5),vals(6));adot(vals(2),vals(4),vals(5));...
        rhodot(vals(2),vals(4),vals(6))];
    tspan = [0 800];

    opts = odeset(AbsTol=1E-8,RelTol=1E-8);
    ic = [pphi_i;gamma_i;phi_i;H_i;a_i;rho0];
    [t,data1] = ode45(odes,tspan,ic,opts);


    addot_N = -4*pi/3 * (-2*V(data1(:,3)) + -2*lambda(data1(:,3)) + data1(:,6));
    if sum(addot_N>0)>0
        zeroCheck = addot_N.*circshift(addot_N,-1);
        index1 = find(zeroCheck<0);
        POI = log(data1(index1(1),5));
    else
        POI = NaN;
    end

    end