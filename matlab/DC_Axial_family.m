%% Compute families of Axial  starting from L_i Lyapunov orbit

%clear all 
%close all

global mu options

options=odeset('RelTol',3e-14,'AbsTol',1e-14);

%% Family computation
load_config;
data_folder = config.folder;
mu = config.mu;

%% Choose Lagrangian point: L1, L2, L3 and family type: North, South
% L = 1 for L1, L = 2 for L2, L = 3 for L3
% NS = 1 for Northern family, NS = 2 for Southern family
% k select the Lyapunov orbit that from which the Axial family is generated,

L = 2;
NE = 1;

M = 1000; % Number of orbits to compute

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
    if     L == 1; k = 253;     step = 0.001;
    elseif L == 2; k = 261;     step = 0.001;
    elseif L == 3; k = 1849;    step = 0.001;
    end
elseif strcmp(data_folder, 'GANYMEDE')
    if     L == 1; k = 1054; step = 1e-4;            
    elseif L == 2; k = 1082; step = 1e-4;             
    elseif L == 3; k = 0;    step = 1e-4;
    end
end

%% Restart: 1 or continue: 0
restart = 0;

if restart == 0
    X0 = Axial_family(end,:);

    %% Strategy  (5 for y = 0 mapping, 6 = z = 0 mapping at fixed vz0)
    %set this value to 1 if procedure broke down
    broke_down = 1;
    if broke_down == 0
        fix_xz = 5;
    elseif broke_down == 1
        %switch to 6 when procedure breaks
        fix_xz = 6;
    end

elseif restart == 1

    X0 = Lyapunov_family(k,:);
    Axial_family = zeros(M,6); Axial_family(1,:) = X0;
    Axial_period = zeros(M,1); Axial_period(1) = Lyapunov_period(k);
    Axial_Jacobi = zeros(M,1); Axial_Jacobi(1) = Lyapunov_Jacobi(k);
    Axial_stab   = zeros(M,3); Axial_stab(1,:) = Lyapunov_stab(k,:);
    Axial_alpha_beta   = zeros(M,2); Axial_alpha_beta(1,:) = Lyapunov_alpha_beta(k,:);

    %% Strategy  (5 for y = 0 mapping, 6 = z = 0 mapping at fixed vz0)
    fix_xz = 5;

end

%Initial step is positive for Northeast and negative for Northwest
if NE == 1
    familyStep =  step;
elseif NE == 2
    familyStep = - step;
end

X0 = X0 + [0,0,0,0,0,familyStep]; %step in vz0 direction

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 15; tol = 1e-10;

if restart == 1
    m0 = 2;
elseif restart == 0
    m0 = length(Axial_family) + 1;
end

%% Main cycle start
for m = m0 : M

    %% First solve
    [tf, Xtf] = tf_finder(X0, fix_xz);

    %% Updated initial conditions
    delta_x0 = 1; delta_vy0 = 1; delta_vz0 = 1;
    iter = 0;
    while  (iter < itmax) && ((abs(delta_x0) > tol) || (abs(delta_vz0) > tol) || (abs(delta_vy0) > tol))
        [delta_x0, delta_z0, delta_vy0, delta_vz0, stab, alpha_beta] = diff_corrector(tf, X0, fix_xz);
        X0 = X0 + [delta_x0, 0, 0, 0, delta_vy0, delta_vz0];
        [tf, Xtf] = tf_finder(X0, fix_xz);
        iter = iter + 1;
    end

    fprintf('Orbit number: %d, iterations: %d\n', m, iter);
    Axial_family(m,:) = X0;
    Axial_period(m,:) = 2*tf;
    Axial_stab(m,:)   = stab;
    Axial_alpha_beta(m,:) = alpha_beta;

    %% EOM solve updated
    T = 2*tf; %period of orbit
    tspan = [0 T];
    [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

    %% Jacobi constant (Eq. 14.71)
    Cj = Jacobi_constant(mu, X0);
    Axial_Jacobi(m,:) = Cj;

    %% Third body
    figure(1)
    plot3(yy(:,1),yy(:,2),yy(:,3),'linewidth',.5); hold on

    %% Next guess

    if fix_xz == 3 || fix_xz == 4
        X0 = X0 + [0, 0, 0, 0,familyStep,0];
    elseif fix_xz == 5 || fix_xz == 6
        X0 = X0 + [0, 0, 0, 0, 0,familyStep];
    end

end
