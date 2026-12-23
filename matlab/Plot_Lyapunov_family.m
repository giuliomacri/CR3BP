%% Plot the Lyapunov family of orbits

%clear all; 
%close all;

global mu options

load_config;
data_folder = config.folder;
mu = config.mu;

options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Choose Lagrangian point: L1, L2, L3
%L = 1 for L1, L = 2 for L2

L = 1;

if L == 1
    load(fullfile(data_folder, "Lyapunov_family_L1.mat")); 
elseif L == 2
    load(fullfile(data_folder, "Lyapunov_family_L2.mat"));
elseif L == 3
    load(fullfile(data_folder, "Lyapunov_family_L3.mat")); 
end


%% Plot
if strcmp(data_folder, 'MOON')
    if L == 1
        bif = [47, 253];
    elseif L == 2
        bif = [96, 261];
    elseif L == 3
        bif = [1599, 1849, 1868];
    end

    if L == 1
        plot_range = [1: 7*4 :252, 253 :7 :600];
    elseif L == 2
        plot_range = [1: 7*4 :252, 253 :7 :500];
    elseif L == 3
        plot_range = [1: (7*4)*2 :1000, 1001 :(7)*2 :1980];
    end
elseif strcmp(data_folder, 'GANYMEDE')

    bif = [1];
    plot_range = 1 : 50 : length(Lyapunov_family);
end


%% Recompute stab indices and alpha/beta
recompute_stab = 0;

if recompute_stab == 1

    Lyapunov_stab = zeros(length(Lyapunov_family),3);
    Lyapunov_alpha_beta = zeros(length(Lyapunov_family),2);

    for m = 1 : length(Lyapunov_family)    % all orbits
    
        X0 = Lyapunov_family(m,:);

        %% EOM solve updated
        T = Lyapunov_period(m);
        tspan = [0 T];
        [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

        %max_z0(m) = max(yy(:,3));

        %% If stability index needs to be recomputed
        full = 0;
        [stab, alpha_beta] = stab_index(T, X0, full);
        Lyapunov_stab(m,:) = stab;
        Lyapunov_alpha_beta(m,:) = alpha_beta;

    end
end

%% Plot Lagrangian Points
lagrangian_plotter(mu,L)

%% Plot of orbits 
ghost = 0;
view_angle = [0 90];
family_plotter(options, Lyapunov_family, Lyapunov_Jacobi, Lyapunov_period, plot_range, ghost, view_angle, bif, L)

%% Broucke diagram, Stability indices and Period plots
%last few indices of L3 are bad for some reason (Bifurcation ?)

bad = [0 0 20];
max_range = [plot_range(end), bad(L)];
broucke_str = ['Broucke diagram of $L_', num2str(L), '$ Lyapunov family'];
Broucke_diagram(Lyapunov_alpha_beta, Lyapunov_Jacobi, max_range,broucke_str)

% Log scale: 0 for linear, 1 for logaritmic
log_scale = 0;
stab_str = ['Stability indices of $L_', num2str(L), '$ Lyapunov family'];
stab_plotter(Lyapunov_family, Lyapunov_stab, Lyapunov_Jacobi, max_range, log_scale, stab_str)


period_str = ['Periods of $L_', num2str(L), '$ Lyapunov family'];
period_plotter(Lyapunov_family, Lyapunov_period, Lyapunov_Jacobi, max_range, period_str)

%% Table output
xyz = [1, 5];
LaTeX_table_maker(xyz, bif, Lyapunov_family(1:plot_range(end),:), Lyapunov_period(1:plot_range(end),:),...
                            Lyapunov_Jacobi(1:plot_range(end),:),  Lyapunov_stab(1:plot_range(end),:))
