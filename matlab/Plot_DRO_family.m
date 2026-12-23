%% Plot the DRO family of orbits

clear all; 
close all;


global mu options

mu = 0.0121505856; %Earth-Moon
options=odeset('RelTol',1e-10,'AbsTol',1e-10);


load("MOON/DRO_family.mat"); 

%% Recompute stab indices and alpha/beta
recompute_stab = 0;

if recompute_stab == 1

    DRO_stab = zeros(length(DRO_family),3);
    DRO_alpha_beta = zeros(length(DRO_family),2);

    for m = 1 : length(DRO_family)    % all orbits
    
        X0 = DRO_family(m,:);

        %% EOM solve updated
        T = DRO_period(m);
        tspan = [0 T];
        [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

        %max_z0(m) = max(yy(:,3));

        %% If stability index needs to be recomputed
        full = 0; %0: use half period, 1: full period
        [stab, alpha_beta] = stab_index(T, X0, full);
        DRO_stab(m,:) = stab;
        DRO_alpha_beta(m,:) = alpha_beta;

    end
end

%% Plot
%orbit 1161 is a resonant orbit not a DRO
plot_range = 1: 20 :1160; 

%% Plot Lagrangian Points
lagrangian_plotter(mu, 0)

%% Plot of orbits 
ghost = 0;
view_angle = [0 90];
bif = 0; L = 0;

family_plotter(options, DRO_family, DRO_Jacobi, DRO_period, plot_range, ghost, view_angle, bif, L)


%% Broucke diagram and Stability indices
%last few indices are bad for some reason

max_range = plot_range(end);
broucke_str = 'Broucke diagram of DRO family';
Broucke_diagram(DRO_alpha_beta, DRO_Jacobi, max_range, broucke_str)

% Log scale: 0 for linear, 1 for logaritmic
log_scale = 0;
stab_str = 'Stability indices of DRO family';
stab_plotter(DRO_family, DRO_stab, DRO_Jacobi, max_range, log_scale,stab_str)

period_str = 'Periods of DRO family';
period_plotter(DRO_family, DRO_period, DRO_Jacobi, max_range, period_str)


%% Table output
xyz = [1, 5];
LaTeX_table_maker(xyz, bif, DRO_family(1:plot_range(end),:), DRO_period(1:plot_range(end),:), ...
                            DRO_Jacobi(1:plot_range(end),:), DRO_stab(1:plot_range(end),:))
