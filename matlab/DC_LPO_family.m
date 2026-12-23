%% Compute families of LPO orbit

clear all
close all

global mu options

options=odeset('RelTol',1e-12,'AbsTol',1e-12);

%% Family computation
mu = 0.0121505856; %Earth-Moon

%% Initialize plot
lagrangian_plotter(mu,0); hold on

%% Eastern or Western LPO?
% 1: Western, 2: Eastern

WE = 1;

%% Initialize LPO

M = 1000; % Number of orbits to compute
newstart = 1; %1 start from scratch, else restart family from breakpoint

if newstart == 1

    LPO_family = zeros(M,6);
    LPO_period = zeros(M,1);
    LPO_Jacobi = zeros(M,1);
    LPO_stab   = zeros(M,3);
    LPO_alpha_beta = zeros(M,2);

    %% Initial value for LPO
    if WE == 1
        X0 = [9.8e-1, 0.0, 0.0,	0.0, -1.2e0, 0.0];
    elseif WE == 2
        %Beginning
        %X0 = [1.0665, 0.0, 0.0, 0.0, 3.0863e-1, 0.0]; %from JPL
        X0 = [0.93055,0,0,0,-0.45073,0]; %the one above at T/2 
    end
else
    if WE == 1
        load("MOON/LPO_west_family.mat");
    elseif WE == 2
        load("MOON/LPO_east_family.mat");
    end
    newstart = length(LPO_family);
    X0 = LPO_family(newstart,:);
end

%% Strategy (1 = x0 fixed, 2 = z0 fixed)
fix_xz = 1;

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 30; tol = 1e-11;

for m = newstart:M

    if WE == 1
        %familyStep =  0.0002/8;
        if m <= 600
            familyStep = - 0.0002;
        else
            familyStep = - 0.0002/8;
        end
    elseif WE == 2
        familyStep =  0.0002/32;
    end

    %% First solve
    [tf, Xtf] = tf_finder(X0, fix_xz);

    %% Updated initial conditions
    delta_x0 = 1; delta_vy0 = 1; delta_z0 = 1;
    iter = 0;
    safe_fact = 1;
    while  (iter < itmax) && ((abs(delta_x0) > tol) || (abs(delta_z0) > tol) || (abs(delta_vy0) > tol))
        [delta_x0, delta_z0, delta_vy0, delta_vz0, stab, alpha_beta] = diff_corrector(tf, X0, fix_xz);

        if norm(delta_vy0) > 1e-3
            delta_y0 = delta_vy0/norm(delta_vy0) * 1e-3;
        end
        X0 = X0 + safe_fact*[delta_x0, 0, delta_z0, 0, delta_vy0, 0];
        [tf, Xtf] = tf_finder(X0, fix_xz);
        iter = iter + 1;
    end

    fprintf('Orbit number: %d, iterations: %d\n', m, iter);
    LPO_family(m,:) = X0;
    LPO_period(m,:) = 2*tf;
    LPO_stab(m,:) = stab;
    LPO_alpha_beta(m,:)   = alpha_beta;

    %% EOM solve updated
    T = 2*tf; %period of orbit
    tspan = [0 T];
    [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

    %% Jacobi constant (Eq. 14.71)
    Cj = Jacobi_constant(mu, X0);
    LPO_Jacobi(m,:) = Cj;

    %% Third body
    figure(1)
    plot3(yy(:,1),yy(:,2),yy(:,3),'linewidth',.5); hold on

    %% Next guess

    if fix_xz == 1
        X0 = X0 + [familyStep, 0,0,0,0,0];
    elseif fix_xz == 2
        X0 = X0 + [0, 0,familyStep,0,0,0];
    end

end
