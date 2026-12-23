%% Plot the Vertical family of orbits
% Note that the bifurcations are actually Axial orbits very close to the
% Verical family by construction but not really vertical orbits as all the others!

clear all; close all;

global mu options

mu = 0.0121505856; %Earth-Moon
options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Choose Lagrangian point: L1, L2, L3 and family type: North, South
%L = 1 for L1, L = 2 for L2, L = 3 for L3

L = 2;

%% Ghost? Yes: 1, No: 0
ghost = 1;

if L == 1 
    load("MOON/Vertical_family_L1.mat"); color = 'r'; 
    plot_range = [1: 20 : 90, 91 : 20 : 647, 651 : 40 : length(Vertical_family), 2283, 2277]; %% 91 is Axial bifurcation
elseif L == 2
    load("MOON/Vertical_family_L2.mat"); color = 'b'; 
    plot_range = [1 : 40 : 2104, 2104];                                         %% 181 is Axial bifurcation  
elseif L == 3
    load("MOON/Vertical_family_L3.mat"); color = 'g';                                %% 612 is Axial bifurcation
    plot_range =  [1 : 30 : 2095, 2095];                
end

%% Recompute stab indices and alpha/beta or max_x
recompute_stab = 0;
compute_max = 0;
if L == 3
    compute_max = 1;
end

if recompute_stab == 1 || compute_max == 1
    
    max_x = zeros(length(Vertical_family),1);
    min_x = zeros(length(Vertical_family),1);

    for m = 1 : length(Vertical_family)    % all orbits
    
        X0 = Vertical_family(m,:);
        T = Vertical_period(m);
        
        %% if max_x needs to be computed
        if compute_max == 1
        
        tspan = [0 T];
        [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

        max_x(m) = max(yy(:,1));
        min_x(m) = min(yy(:,1));
        end
        
        %% If stability index needs to be recomputed
        if recompute_stab == 1
            Vertical_stab = zeros(length(Vertical_family),3);
            Vertical_alpha_beta = zeros(length(Vertical_family),2);

            full = 1;
            [stab, alpha_beta] = stab_index(T, X0, full);
            Vertical_stab(m,:) = stab;
            Vertical_alpha_beta(m,:) = alpha_beta;
        end

    end
end

%% Plot orbits
% Plot bifurcation orbits
if L == 1
    bif = 90; view_angle = [45 15]; 
elseif L == 2 
    bif = 181; view_angle = [45 15];
elseif L == 3 
    bif = 612; view_angle = [45 15]; 
end

ghost_mode = 1;
family_plotter(options, Vertical_family, Vertical_Jacobi, Vertical_period, plot_range, ghost, view_angle, bif, ghost_mode);

%% Plot lagrangian points and labels
labels = 0;
lagrangian_plotter(mu, labels)

%% Broucke diagram and Stability indices
%last few indices are bad for some reason
bad = [0 3 0];

max_bad = [plot_range(end), bad(L)];
max_range = max([bif,max(plot_range)]);


broucke_str = ['Broucke diagram of $L_', num2str(L), '$ Vertical family'];
Broucke_diagram(Vertical_alpha_beta, Vertical_Jacobi, max_bad, broucke_str)

if compute_max == 1
    % Identify orbit on the x axis of the plot
    if L == 1 || L == 2
        identifier = min_x; 
    elseif L == 3
        identifier = max_x;
    end
elseif compute_max == 0
    identifier = Vertical_family(:,1);
end

% Log scale: 0 for linear, 1 for logaritmic
log_scale = 0;
stab_str = ['Stability indices of $L_', num2str(L), '$ Vertical family'];
stab_plotter(identifier, Vertical_stab, Vertical_Jacobi, max_bad, log_scale, stab_str)

period_str = ['Periods of $L_', num2str(L), '$ Vertical family'];
period_plotter(identifier, Vertical_period, Vertical_Jacobi, max_range, period_str)

% Identify orbit on the x axis of the plot
if compute_max == 1
    if L == 1 || L == 2
        figure(2)
        xlabel('$\min x$','interpreter', 'latex');

        figure(4)
        xlabel('$\min x$','interpreter', 'latex');

    elseif L == 3
        figure(2)
        xlabel('$ \max x$','interpreter', 'latex');

        figure(4)
        xlabel('$ \max x$','interpreter', 'latex');
    end
end

%% Table output
xyz = [1, 5, 6];
LaTeX_table_maker(xyz, bif, Vertical_family(1:max_range,:), Vertical_period(1:max_range,:),...
                            Vertical_Jacobi(1:max_range,:),  Vertical_stab(1:max_range,:))
