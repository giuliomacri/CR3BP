%% Compute families of Halo  starting from L_i Lyapunov orbit

clear all;
close all;

global mu options

options=odeset('RelTol',3e-14,'AbsTol',1e-14);

%% Family computation
load_config;
data_folder = config.folder;
mu = config.mu;


%% Choose Lagrangian point: L1, L2 and family type: North, South
% L = 1 for L1, L = 2 for L2, L = 3 for L3
% NS = 1 for Northern family, NS = 2 for Southern family
% k select the Lyapunov orbit that from which the halo family is generated,

L = 2;
NS = 1;

M = 500; % Number of orbits to compute

%% Initialize plot
lagrangian_plotter(mu,L); hold on


if L == 1
    load(fullfile(data_folder, "Lyapunov_family_L1.mat")); 
elseif L == 2
    load(fullfile(data_folder, "Lyapunov_family_L2.mat")); 
elseif L == 3
    load(fullfile(data_folder, "Lyapunov_family_L3.mat")); 
end

if strcmp(data_folder, 'MOON')
    if     L == 1; k = 47;      step = 0.001;
    elseif L == 2; k = 96;      step = 0.001;
    elseif L == 3; k = 1599;    step = 0.008;
    end
elseif strcmp(data_folder, 'GANYMEDE')
    if     L == 1; k = 304; step = 1e-4;            %1054  
    elseif L == 2; k = 342; step = 1e-4;            %1082 
    elseif L == 3; k = 0;   step = 1e-3;
    end
end

X0 = Lyapunov_family(k,:);

Halo_family = zeros(M,6); Halo_family(1,:) = X0;
Halo_period = zeros(M,1); Halo_period(1) = Lyapunov_period(k);
Halo_Jacobi = zeros(M,1); Halo_Jacobi(1) = Lyapunov_Jacobi(k);
Halo_stab   = zeros(M,3); Halo_stab(1,:) = Lyapunov_stab(k,:);
Halo_alpha_beta   = zeros(M,2); Halo_alpha_beta(1,:) = Lyapunov_alpha_beta(k,:);


%Initial step is positive for North and negative for South
if NS == 1
    familyStep =  step;
elseif NS == 2
    familyStep = - step;
end

X0 = X0 + [0,0,familyStep,0,0,0];

%% Strategy (1 = x0 fixed, 2 = z0 fixed)
fix_xz = 2; %start with fixed z0 then switch to fixed x0 for Halo

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 15; tol = 1e-11;

%% Main cycle start
for m = 2:M %start from 2 because 1 is Lyapunov

    %% First solve
    [tf, Xtf] = tf_finder(X0,fix_xz);

    %% Updated initial conditions
    delta_x0 = 1; delta_vy0 = 1; delta_z0 = 1;
    iter = 0;
    while  (iter < itmax) && ((abs(delta_x0) > tol) || (abs(delta_z0) > tol) || (abs(delta_vy0) > tol))
        [delta_x0, delta_z0, delta_vy0, delta_vz0, stab, alpha_beta] = diff_corrector(tf, X0, fix_xz);
        X0 = X0 + [delta_x0, 0, delta_z0, 0, delta_vy0, 0];
        [tf, Xtf] = tf_finder(X0,fix_xz);
        iter = iter + 1;
    end

    fprintf('Orbit number: %d, iterations: %d\n', m, iter);

    Halo_family(m,:) = X0;
    Halo_period(m,:) = 2*tf;
    Halo_stab(m,:)   = stab;
    Halo_alpha_beta(m,:)  = alpha_beta;


    x0 = Halo_family(m,1); z0 = Halo_family(m,3);
    if m > 2
        if ( abs(x0 - x0_old) > abs(z0 - z0_old) )
            fix_xz = 1;
            if L == 1
                familyStep =  step;
            elseif L == 2
                familyStep = - step;
            elseif L == 3
                familyStep =  step;
            end
        else
            fix_xz = 2;
            if NS == 1
                familyStep =  step;
            elseif NS == 2
                familyStep = - step;
            end
        end
    end
    x0_old = x0;
    z0_old = z0;

    %% EOM solve updated
    T = 2*tf; %period of orbit
    tspan = [0 T];
    [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

    %% Jacobi constant (Eq. 14.71)
    Cj = Jacobi_constant(mu, X0);
    Halo_Jacobi(m,:) = Cj;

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
