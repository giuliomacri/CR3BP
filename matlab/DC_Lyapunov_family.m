%% Compute families of L_i Lyapunov orbit

clear all; % need this because CR3BP_eom uses persistent variables
close all;

global mu options

options=odeset('RelTol',3e-14,'AbsTol',1e-14);

%% Family computation
load_config;

mu = config.mu;

%mu = 0.0121505856; %Earth-Moon
%mu = 7.804e-5; %Jupiter-Ganymede
% radii_dist = [69911, 2634.1, 1070000]; %Jupiter radius, Ganymede radius, J-G distance
% labels = {'Jupiter', 'Ganymede'};


M = 5000; % Number of orbits to compute
Lyapunov_family = zeros(M,6);
Lyapunov_period = zeros(M,1);
Lyapunov_Jacobi = zeros(M,1);
Lyapunov_stab   = zeros(M,3);
Lyapunov_alpha_beta   = zeros(M,2);

%% Choose Lagrangian point: L1, L2, L3
% L = 1 for L1, L = 2 for L2, L = 3 for L3

L = 3;

%% Initialize plot
lagrangian_plotter(mu,L); hold on

wloguess = 1e-3 ; 
%ctdays = 27.3/(2*pi); %6.165e5 / 3600 / 24 / (2*pi); %Ganymede %

if L == 1
    X0 = center_manifold_guess(1,0,wloguess,L);
elseif L == 2
    X0 = center_manifold_guess(-1,0,wloguess,L);
elseif L == 3
    X0 = center_manifold_guess(1,0,wloguess,L);
end

%% Strategy (1 = x0 fixed)
fix_xz = 1;

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 10; tol = 1e-11; step = 1e-4;

for m = 1:M

        if L == 1
            familyStep= - step;
        elseif L == 2
            familyStep =  step;
        elseif L == 3
            familyStep = - step;
        end
    

    %% First solve
    [tf, Xtf] = tf_finder(X0, fix_xz); 

    %% Updated initial conditions
    delta_x0 = 1; delta_vy0 = 1; delta_z0 = 1;
    iter = 0;
    while  (iter < itmax) && ((abs(delta_x0) > tol) || (abs(delta_z0) > tol) || (abs(delta_vy0) > tol))
        [delta_x0, delta_z0, delta_vy0, delta_vz0, stab, alpha_beta] = diff_corrector(tf, X0, fix_xz);

        X0 = X0 + [delta_x0, 0, delta_z0, 0, delta_vy0, 0];
        [tf, Xtf] = tf_finder(X0, fix_xz);
        iter = iter + 1;
    end

    fprintf('Orbit number: %d, iterations: %d\n', m, iter);
    Lyapunov_family(m,:) = X0;
    Lyapunov_period(m,:) = 2*tf;
    Lyapunov_stab(m,:) = stab;
    Lyapunov_alpha_beta(m,:) = alpha_beta;

    %% EOM solve updated
    T = 2*tf; %period of orbit
    tspan = [0 T];
    [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);


    %% Jacobi constant (Eq. 14.71)
    Cj = Jacobi_constant(mu, X0);
    Lyapunov_Jacobi(m,:) = Cj;


    %% Third body
    figure(1)
    plot3(yy(:,1),yy(:,2),yy(:,3),'linewidth',.5); hold on

    %% Next guess

    if fix_xz == 1
        X0 = X0 + [familyStep, 0,0,0,0,0];
    end

end
