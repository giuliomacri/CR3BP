%% Plot the Axial family of orbits

clear all; 
close all;

global mu options

load_config;
data_folder = config.folder;
mu = config.mu;

options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Choose Lagrangian point: L1, L2, L3 and family type: North, South
%L = 1 for L1, L = 2 for L2, L = 3 for L3

%NEW = 1 for current family, NEW = 2 for the symmetric family, i.e North-east to North-west and viceversa. 

L = 1;
NEW = 1;

%% Ghost? Yes: 1, No: 0
ghost = 1;

if L == 1
    load(fullfile(data_folder, "Axial_family_L1_NE.mat")); view_angle = [45 15];
elseif L == 2
    load(fullfile(data_folder, "Axial_family_L2_NW.mat")); view_angle = [-45 15];
elseif L == 3
    load(fullfile(data_folder, "Axial_family_L3_NE.mat")); view_angle = [45 15];
end


%% Plot
if strcmp(data_folder, 'MOON')
    if L == 1
        plot_range = 1 : 5 : 444;
    elseif L == 2
        plot_range = 1 : 5 : 436;
    elseif L == 3
        plot_range = 1 : 15 : 873;
    end

    if L == 1
        bif = [1, 444];
    elseif L == 2
        bif = [1, 436]; 
    elseif L == 3
        bif = [1, 873];
    end

elseif strcmp(data_folder, 'GANYMEDE')
    bif = 1;
    plot_range = 1 : 5 : length(Axial_family);
end


if NEW == 2
    Axial_family(:,6) = - Axial_family(:,6);
end


%% Recompute stab indices and alpha/beta
recompute_stab = 1;

if recompute_stab == 1

    Axial_stab = zeros(length(Axial_family),3);
    Axial_alpha_beta = zeros(length(Axial_family),2);

    for m = 1 : length(Axial_family)  % all orbits
    
        X0 = Axial_family(m,:);

        %% EOM solve updated
        T = Axial_period(m);
        tspan = [0 T];
        [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

        %max_z0(m) = max(yy(:,3));

        %% If stability index needs to be recomputed
        full = 1;
        [stab, alpha_beta] = stab_index(T, X0, full);
        Axial_stab(m,:) = stab;
        Axial_alpha_beta(m,:) = alpha_beta;

    end
end


family_plotter(options, Axial_family, Axial_Jacobi, Axial_period, plot_range, ghost, view_angle, bif, L)

%% Plot lagrangian points and labels

lagrangian_plotter(mu, L)


%% Broucke diagram and Stability indices
%last few indices are bad for some reason

max_range = max([bif,plot_range(end)]);
broucke_str = ['Broucke diagram of $L_', num2str(L), '$ Axial family'];
Broucke_diagram(Axial_alpha_beta, Axial_Jacobi, max_range, broucke_str)

% Log scale: 0 for linear, 1 for logaritmic
log_scale = 0;
stab_str = ['Stability indices of $L_', num2str(L), '$ Axial family'];
stab_plotter(Axial_family, Axial_stab, Axial_Jacobi, max_range, log_scale,stab_str)

period_str = ['Periods of $L_', num2str(L), '$ Axial family'];
bad = 1;
period_plotter(Axial_family(1+bad:end,:), Axial_period(1+bad:end), Axial_Jacobi(1+bad:end), max_range-bad, period_str)

%% Table output
xyz = [1, 5, 6];
LaTeX_table_maker(xyz, bif, Axial_family(1:max_range,:), Axial_period(1:max_range,:),...
                            Axial_Jacobi(1:max_range,:),  Axial_stab(1:max_range,:))
