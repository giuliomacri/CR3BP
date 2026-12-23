%% Plot the LPO family of orbits

clear all; 
close all;

global mu options

mu = 0.0121505856; %Earth-Moon
options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Choose Western (1) or Eastern (2) family
WE = 1;

if WE == 1
    load("MOON/LPO_west_family.mat");
elseif WE == 2
    load("MOON/LPO_east_family.mat");
end

%% Recompute stab indices and alpha/beta
recompute_stab = 0;

if recompute_stab == 1

    LPO_stab = zeros(length(LPO_family),3);
    LPO_alpha_beta = zeros(length(LPO_family),2);

    for m = 1 : length(LPO_family)    % all orbits
    
        X0 = LPO_family(m,:);

        %% EOM solve updated
        T = LPO_period(m);
        tspan = [0 T];
        [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

        %max_z0(m) = max(yy(:,3));

        %% If stability index needs to be recomputed
        full = 0; %0: use half period, 1: full period
        [stab, alpha_beta] = stab_index(T, X0, full);
        LPO_stab(m,:) = stab;
        LPO_alpha_beta(m,:) = alpha_beta;

    end
end

%% Plot
if WE == 1
    a = 5;
    plot_range = [1: a : 600, 601: 8*a :834, 810, 834];
elseif WE == 2
    a = 30;
    %plot_range = [1: a : 300, 301: 8*a : 480, 430, 480, 481: 4 : 541];
    plot_range = [1: a : 300, 301: 8*a : 480,  481: 10 : 534, 534];

    a = 50;
    plot_range = [1: a : 3948, 3954: 2*a : 4349];
end

%% Plot Lagrangian Points
lagrangian_plotter(mu, 1)

%% Plot of orbits 
ghost = 0;
view_angle = [0 90];
bif = 0; L = 0;

family_plotter(options, LPO_family, LPO_Jacobi, LPO_period, plot_range, ghost, view_angle, bif, L)


%% Broucke diagram and Stability indices
%last few indices are bad for some reason

max_range = plot_range(end);
if WE == 1
    broucke_str = 'Broucke diagram of Western LPO family';
    stab_str = 'Stability indices of Western LPO family';
    period_str = 'Periods of Western LPO family';
elseif WE == 2
    broucke_str = 'Broucke diagram of Eastern LPO family';
    stab_str = 'Stability indices of Eastern LPO family';
    period_str = 'Periods of Eastern LPO family';
end

Broucke_diagram(LPO_alpha_beta, LPO_Jacobi, max_range, broucke_str)

% Log scale: 0 for linear, 1 for logaritmic
log_scale = 0;
stab_plotter(LPO_family, LPO_stab, LPO_Jacobi, max_range, log_scale,stab_str)


period_plotter(LPO_family, LPO_period, LPO_Jacobi, max_range, period_str)

%% Table output
xyz = [1, 5];
LaTeX_table_maker(xyz, bif, LPO_family(1:plot_range(end),:), LPO_period(1:plot_range(end),:), ...
                            LPO_Jacobi(1:plot_range(end),:), LPO_stab(1:plot_range(end),:))
