%% Plot the Halo family of orbits

%clear all; 
%close all;

global mu options

load_config;
data_folder = config.folder;
mu = config.mu;

options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Choose Lagrangian point: L1, L2, L3 and family type: North, South
%L = 1 for L1, L = 2 for L2, L = 3 for L3
% NS = 1 for Northern family, NS = 2 for Southern family

L = 1;
NS = 1;

%% Ghost? Yes: 1, No: 0
ghost = 1;

if L == 1
    load(fullfile(data_folder, "Halo_family_north_L1.mat")); view_angle = [45 15];
elseif L == 2
    load(fullfile(data_folder, "Halo_family_north_L2.mat")); view_angle = [-45 15];
elseif L == 3
    load(fullfile(data_folder, "Halo_family_north_L3.mat")); view_angle = [45 15];
end


if NS == 2
    Halo_family(:,3) = - Halo_family(:,3);
end

%% Plot
if strcmp(data_folder, 'MOON')
    if L == 1
        plot_range = 1 : 5 : length(Halo_family) - 300; %450 %Not all orbits are plotted (Subtract 469 to exclude orbits crossing the Moon)
    elseif L == 2
        plot_range = 1 : 5 : length(Halo_family);
    elseif L == 3
        plot_range = 1 : 5 : length(Halo_family) ;     % Subtract 20 to exclude orbits crossing the Earth
    end

    if L == 1
        bif = 1; view_angle = [45 15];
    elseif L == 2 
         %bif = [1, 199, 282, 295, 296]; view_angle = [-45 15]; %Lyapunov, Dragonfly, 9:2 NRHO, Butterfly
         bif = [1, 282, 295]; view_angle = [-45 15]; %Lyapunov, 4:1, 9:2 NRHO
    elseif L == 3 
        bif = 1; view_angle = [45 15];
    end

elseif strcmp(data_folder, 'GANYMEDE')
    
    bif = 1;
    plot_range = 1 : 5 : length(Halo_family);
end


%% Recompute stab indices and alpha/beta or max_x
recompute_stab = 0;
compute_max = 0;

if recompute_stab == 1 || compute_max == 1
    
    max_x = zeros(length(Halo_family),1);
    min_x = zeros(length(Halo_family),1);

    for m = 1 : length(Halo_family)    % all orbits
    
        X0 = Halo_family(m,:);
        T = Halo_period(m);
        
        %% if max_x needs to be computed
        if compute_max == 1

        tspan = [0 T];
        [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

        max_x(m) = max(yy(:,1));
        min_x(m) = min(yy(:,1));
        end
        
        %% If stability index needs to be recomputed
        if recompute_stab == 1
            Halo_stab = zeros(length(Halo_family),3);
            Halo_alpha_beta = zeros(length(Halo_family),2);

            full = 0;
            [stab, alpha_beta] = stab_index(T, X0, full);
            Halo_stab(m,:) = stab;
            Halo_alpha_beta(m,:) = alpha_beta;
        end

    end
end


family_plotter(options, Halo_family, Halo_Jacobi, Halo_period, plot_range, ghost, view_angle, bif, L)

%% Plot lagrangian points and labels
labels = L;
lagrangian_plotter(mu, labels)

%% Broucke diagram and Stability indices
%last few indices are bad for some reason
bad = [160 0 20];

max_range = [plot_range(end), bad(L)];

broucke_str = ['Broucke diagram of $L_', num2str(L), '$ Halo family'];
Broucke_diagram(Halo_alpha_beta, Halo_Jacobi, max_range, broucke_str)


if L == 1 || L == 3
    identifier = Halo_family(:,3);
elseif L == 2
    identifier = Halo_family(:,1);
end

 
% Log scale: 0 for linear, 1 for logaritmic
log_scale = 0;
stab_str = ['Stability indices of $L_', num2str(L), '$ Halo family'];
stab_plotter(identifier, Halo_stab, Halo_Jacobi, max_range, log_scale,stab_str)

period_str = ['Periods of $L_', num2str(L), '$ Halo family'];
period_plotter(Halo_family, Halo_period, Halo_Jacobi, max_range, period_str)


if L == 1 || L == 3
    figure(2)
    xlabel('$z_0$','interpreter', 'latex');
elseif L == 2
    figure(2)
    xlabel('$x_0$','interpreter', 'latex');
end


% if compute_max == 1
%     % Identify orbit on the x axis of the plot
%     if L == 1 || L == 2
%         identifier = min_x; 
%     elseif L == 3
%         identifier = max_x;
%     end
% % Identify orbit on the x axis of the plot
% if compute_max == 1
%     if L == 1 || L == 2
%         figure(3)
%         xlabel('$\min x$','interpreter', 'latex');
%     elseif L == 3
%         figure(3)
%         xlabel('$ \max x$','interpreter', 'latex');
%     end
% end


%% Table output
xyz = [1, 3, 5];
LaTeX_table_maker(xyz, bif, Halo_family(1:plot_range(end),:), Halo_period(1:plot_range(end),:),...
                            Halo_Jacobi(1:plot_range(end),:),  Halo_stab(1:plot_range(end),:))
