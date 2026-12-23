%% Compute families of Vertical  starting from L_i Axial orbit
% Note that the strategy exploiting double simmetry for the vertical orbits
% does not allow for  direct computation of the stability indices,
% which needs to be computed later in the Plot_Vertical.m script

%clear all; close all;

global mu options

options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Family computation
load_config;
data_folder = config.folder;
mu = config.mu;

%% Choose Lagrangian point: L1, L2, L3 and family type: North, South
% L = 1 for L1, L = 2 for L2, L = 3 for L3

L = 1;

M = 1000; % Number of orbits to compute

%% Initialize plot
lagrangian_plotter(mu,L); hold on

if L == 1
    load(fullfile(data_folder, "Axial_family_L1_NE.mat")); 
elseif L == 2
    load(fullfile(data_folder, "Axial_family_L2_NW.mat")); 
elseif L == 3
    load(fullfile(data_folder, "Axial_family_L3_NE.mat")); 
end

if strcmp(data_folder, 'MOON')
    if     L == 1; k = 444;     step = 0.001;
    elseif L == 2; k = 436;     step = 0.001;
    elseif L == 3; k = 873;     step = 0.001;
    end
elseif strcmp(data_folder, 'GANYMEDE')
    if     L == 1; k = 1054; step = 1e-4;            
    elseif L == 2; k = 1082; step = 1e-4;             
    elseif L == 3; k = 0;    step = 1e-4;
    end
end

%% Walk through family
% Remark: after walking in both direction the family has to be manually assembled using Auxiliary_scripts.m
%  1: larger orbits,
% -1: smaller orbits wrt Axial bifurcation
walk_dir = -1;

%% Restart: 1 or continue: 0
restart = 1;

if restart == 0

    X0 = Vertical_family(end,:);

elseif restart == 1

    X0 = Axial_family(k,:);
    Vertical_family = zeros(M,6); Vertical_family(1,:) = X0;
    Vertical_period = zeros(M,1); Vertical_period(1) = Axial_period(k);
    Vertical_Jacobi = zeros(M,1); Vertical_Jacobi(1) = Axial_Jacobi(k);
    Vertical_stab   = zeros(M,3); Vertical_stab(1,:) = Axial_stab(k,:);
    Vertical_alpha_beta   = zeros(M,2); Vertical_alpha_beta(1,:) = Axial_alpha_beta(k,:);
end

if L == 1
    % for the L1 family you need to compute the a portion of the family (in the larger orbits direction)
    % with the same strategy for the Axial orbits and then change
    if X0(6) < 0.9995
        familyStep = + step; %for larger orbits
    else
        familyStep = -step;  %for larger orbits
    end

elseif L ==2
    familyStep = -step; % larger orbits
elseif L ==3
    familyStep = +step; % larger orbits
end

if walk_dir == -1
    familyStep = - familyStep;
end

%% Strategy
% symmetry wrt xy and xz plane is 7

if L == 2 || L == 3
    X0 = X0 + [0,0,0,0,familyStep,0]; %step in vy0 direction
    fix_xz = 7;
elseif L == 1
    if walk_dir == 1
        if X0(6) < 0.9990
            X0 = X0 + [0, 0, 0, 0,0,familyStep]; %step in vz0 direction
            fix_xz = 6;
        else
            X0 = X0 + [0,0,0,0,familyStep,0]; %step in vy0 direction
            fix_xz = 7;
        end
    elseif walk_dir == -1
        X0 = X0 + [0,0,0,0,familyStep,0]; %step in vy0 direction
        fix_xz = 7;
    end
end

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 8; tol = 1e-8;

if restart == 1
    m0 = 1;
elseif restart == 0
    m0 = length(Vertical_family) + 1;
end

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

    m
    Vertical_family(m,:) = X0;
    
    if fix_xz == 7
        Vertical_period(m,:) = 4*tf;
    else
        Vertical_period(m,:) = 2*tf;
    end

    Vertical_stab(m,:)   = stab;
    Vertical_alpha_beta(m,:)   = alpha_beta;


    %% EOM solve updated
    T = 4*tf; %period of orbit
    tspan = [0 T];
    [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);


    %% Jacobi constant (Eq. 14.71)
    Cj = Jacobi_constant(mu, X0);
    Vertical_Jacobi(m,:) = Cj;


    %% Third body
    figure(1)
    plot3(yy(:,1),yy(:,2),yy(:,3),'linewidth',.5); hold on


    %% Next guess
    if L == 2 || L == 3
        X0 = X0 + [0,0,0,0,familyStep,0]; %step in vy0 direction
        fix_xz = 7;
    elseif L == 1
        if walk_dir == 1
            if X0(6) < 0.9990
                X0 = X0 + [0, 0, 0, 0,0,familyStep]; %step in vz0 direction
                fix_xz = 6;
            else
                X0 = X0 + [0,0,0,0,familyStep,0]; %step in vy0 direction
                fix_xz = 7;
            end
        elseif walk_dir == -1
            X0 = X0 + [0,0,0,0,familyStep,0]; %step in vy0 direction
            fix_xz = 7;
        end
    end


end
