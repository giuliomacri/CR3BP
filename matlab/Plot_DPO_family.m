%% Plot the DPO family of orbits
clear all;
close all;

global mu options

mu = 0.0121505856; %Earth-Moon
options=odeset('RelTol',1e-10,'AbsTol',1e-10);

load("MOON/DPO_family.mat");

%% Recompute stab indices and alpha/beta
recompute_stab = 0;

if recompute_stab == 1

    DPO_stab = zeros(length(DPO_family),3);
    DPO_alpha_beta = zeros(length(DPO_family),2);

    for m = 1 : length(DPO_family)    % all orbits

        X0 = DPO_family(m,:);

        %% EOM solve updated
        T = DPO_period(m);
        tspan = [0 T];
        [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

        %max_z0(m) = max(yy(:,3));

        %% If stability index needs to be recomputed
        full = 0; %0: use half period, 1: full period
        [stab, alpha_beta] = stab_index(T, X0, full);
        DPO_stab(m,:) = stab;
        DPO_alpha_beta(m,:) = alpha_beta;

    end
end

%% Plot
a = 10; %was 5
plot_range = [1: a : 231,264:8*a:930]; %The last 4-6 orbits are very funny shaped

%% Plot Lagrangian Points
lagrangian_plotter(mu, 1)

%% Plot of orbits
ghost = 0;
view_angle = [0 90];
bif = 0; L = 0;

family_plotter(options, DPO_family, DPO_Jacobi, DPO_period, plot_range, ghost, view_angle, bif, L)


%% Broucke diagram and Stability indices
%last few indices are bad for some reason

max_range = plot_range(end);
broucke_str = 'Broucke diagram of DPO family';
Broucke_diagram(DPO_alpha_beta, DPO_Jacobi, max_range, broucke_str)

% Log scale: 0 for linear, 1 for logaritmic
log_scale = 0;
stab_str = 'Stability indices of DPO family';
stab_plotter(DPO_family, DPO_stab, DPO_Jacobi, max_range, log_scale,stab_str)

period_str = 'Periods of DPO family';
period_plotter(DPO_family, DPO_period, DPO_Jacobi, max_range, period_str)

%% Table output
xyz = [1, 5];
LaTeX_table_maker(xyz, bif, DPO_family(1:plot_range(end),:), DPO_period(1:plot_range(end),:), ...
    DPO_Jacobi(1:plot_range(end),:), DPO_stab(1:plot_range(end),:))
