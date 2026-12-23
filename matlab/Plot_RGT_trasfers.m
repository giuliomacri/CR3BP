%% Two impulse tramsfer from resonant NRHO to RGT
close all
clear all % clear without all causes issues with globals

global mu options C S RM GFE_nxm

% Degree and order of gravity field expansion nxm
GFE_nxm = 0;

% Load Lunar gravity model
[mu, RM, C, S] = load_LGM;

[x_E, x_M, x_com] = body_position_CR3BP(mu);

% Initialize tolerances
ode_tol = 1e-10;

options=odeset('RelTol',ode_tol,'AbsTol',ode_tol);


%% Number of trajectories
Nti = 100;

%% Range of eps values
eps_vec = [1e-2 : 1e-2 : 1e-1];

%% Delta V in unstable direction is applied in velocity only?
DV_option = 1;

%% Choose RGT orbit number of cycles and inclination
n_cycle = 300;
incl_target =70;
%% Choose Lagrangian point: L1, L2
L = 2;

if L == 1
    load("MOON/Halo_family_north_L1.mat"); 
elseif L == 2
    load("MOON/Halo_family_north_L2.mat");
end

%% Choose NRHO orbit on period in p:q resonance  res = [4 1], [9 2]
pq = [4 1]; 
T_target = 2*pi / pq(1) * pq(2);

[X0, T, Cj_NRHO, stab_NRHO] = period_DC_family(T_target, L, 'Halo');

% Applies traslation plus symmetries to compute South Halo orbit in Moon centered frame starting from North Halo in COM frame
sign_com2moon = 1;
sym_id = [1 3];
X0 = symmetries_CR3BP(X0, sym_id, sign_com2moon);

%% Load RGT
GFE_load = 0;

if length(GFE_load) == 1
    filename = sprintf('RGT_%d_%dx%d', n_cycle, GFE_load, GFE_load);
elseif length(GFE_load) == 2
    filename = sprintf('RGT_%d_%dx%d', n_cycle, GFE_load(1), GFE_load(2));
end

load(fullfile('MOON', filename),'-regexp','^(?!GFE_nxm$).')

% Find RGT orbit close to target inclination
for j = 1: length(RGT_family(:,1))
    [a, e, incl(j), Omega, w, nu, r_mag] = cart2kep(RGT_family(j,:), mu);
end
incl = incl * 180/pi;
incl_diff = incl - incl_target;
[min_diff, ind] = min(abs(incl_diff));
incl_true = incl(ind);

T_RGT  = RGT_period(ind);
X0_RGT = RGT_family(ind,:);

% compute RGT
[t_RGT,X_RGT]=ode89(@CR3BP_eom_Moon,[0 T_RGT],X0_RGT,options);

% compute Gateway
tspan_lin = linspace(0,T,5e3);
[t_Li,X_Li]=ode89(@CR3BP_eom_Moon,tspan_lin,X0,options);


if L == 1
    t_L1 = t_Li; X_L1 = X_Li;
elseif L == 2
    t_L2 = t_Li; X_L2 = X_Li;
end

% Display eigenvalues
[vs,vu,D] = manifold_eig_Moon(T, X0);

if length(D) == 2
    fprintf('P.O. has 1 unstable/stable pair of eigenvalues: D = %.2f, 1/D = %.2f  \n', D(2), D(1));
elseif length(D) == 4
    fprintf('P.O. has 2 unstable/stable pairs of eigenvalues: D1 = %.2f, 1/D1 = %.2f D2 = %.2f, 1/D2 = %.2f \n', D(4), D(1), D(3), D(2));
end

%% Time span integration for the manifold (1 lunar months)
tspanifold = [0 T_RGT];

% Discretize orbit
time_discrete = 1 : floor(length(t_Li)/Nti) : length(t_Li);

% Initialize
NTOT = length(time_discrete) * length(eps_vec);
large_value = 1e10;
ca_tau = zeros(NTOT, 6);
ca_point1 = zeros(NTOT, 6);
ca_point1_0 = zeros(NTOT, 6);
ca_point2 = zeros(NTOT, 6);
ca_point2_0 = zeros(NTOT, 6);
ca_time1 = large_value * ones(NTOT, 1);
ca_dist1 = large_value * ones(NTOT, 1);
ca_time2 = large_value * ones(NTOT, 1);
ca_dist2 = large_value * ones(NTOT, 1);
DVA_ca =  large_value * ones(NTOT, 1);
DVB_ca1 = large_value * ones(NTOT, 1);
DVB_ca2 = large_value * ones(NTOT, 1);
DV_tot1 = large_value * ones(NTOT, 1);
DV_tot2 = large_value * ones(NTOT, 1);

nti = 1;


for ti = time_discrete

    [vs,vu,D] = manifold_eig_Moon(T, X_Li(ti,:));

    % if there are 2 stable and 2 unstable eigenvectors pick those corresponding to the largest D / smallest 1/D
    if length(D) == 4
        vs = vs(1,:); vu = vu(1,:);
    end

    if DV_option == 1
        vu(1:3) = 0 * vu(1:3);
    end

    %% eps cycle, need to stay after nti = 1
    for eps = eps_vec

        % Compute unstable branches
        X0_u1 = X_Li(ti,:) + eps * vu;
        X0_u2 = X_Li(ti,:) - eps * vu;
        [t_u1,X_u1]=ode89(@CR3BP_eom_Moon,tspanifold,X0_u1,options);
        [t_u2,X_u2]=ode89(@CR3BP_eom_Moon,tspanifold,X0_u2,options);

        % Compute closest approaches to RGT
        sample_size = 3e4;
        threshold = 1 / 384000; %10 km
        [ica1, ica_RGT1, dist1] = closest_approach(t_u1, X_u1, t_RGT, X_RGT, 'physical', sample_size, threshold);
        [ica2, ica_RGT2, dist2] = closest_approach(t_u2, X_u2, t_RGT, X_RGT, 'physical', sample_size, threshold);

        % Check that the trajectory does not impact the Moon prior to the closest approach
        moon_dist1 = min(vecnorm(X_u1(1:ica1, 1:3), 2, 2));
        moon_dist2 = min(vecnorm(X_u2(1:ica2, 1:3), 2, 2));

        % Delta V at NRHO
        DVA_ca(nti) = norm(eps * vu(4:6));

        
        ca_tau(nti) = t_Li(ti)/T; % parametrized time along NRHO

        if ~isempty(ica1) && moon_dist1 > RM
            
            ca_point1(nti,:) = X_u1(ica1,:);
            ca_point1_0(nti,:) = X_u1(1,:);
            ca_time1(nti) = t_u1(ica1);
            ca_dist1(nti) = dist1;
            DVB_ca1(nti) = norm(X_u1(ica1,4:6) - X_RGT(ica_RGT1,4:6));
            DV_tot1(nti) = (DVA_ca(nti) + DVB_ca1(nti));

            vA1 = X_Li(ti, 4:6); vA2 =  X0_u1(4:6);
            DVA_angle1(nti) = 180/pi * atan2(norm(cross(vA1,vA2)),dot(vA1,vA2));

            vB1 = X_u1(ica1,4:6); vB2 = X_RGT(ica_RGT1,4:6);
            DVB_angle1(nti) = 180/pi * atan2(norm(cross(vB1,vB2)),dot(vB1,vB2));
        else
            ca_time1(nti) = large_value;
            ca_dist1(nti) = large_value;
        end

        if ~isempty(ica2) && moon_dist2 > RM
            ca_point2(nti,:) = X_u2(ica2,:);
            ca_point2_0(nti,:) = X_u2(1,:);
            ca_time2(nti) = t_u2(ica2);
            ca_dist2(nti) = dist2;
            DVB_ca2(nti) = norm(X_u2(ica2,4:6) - X_RGT(ica_RGT2,4:6));
            DV_tot2(nti) = (DVA_ca(nti) + DVB_ca2(nti));

            vA1 = X_Li(ti, 4:6); vA2 = X0_u2(4:6);
            DVA_angle2(nti) = 180/pi * atan2(norm(cross(vA1,vA2)),dot(vA1,vA2));

            vB1 = X_u2(ica2,4:6); vB2 = X_RGT(ica_RGT2,4:6);
            DVB_angle2(nti) = 180/pi * atan2(norm(cross(vB1,vB2)),dot(vB1,vB2));
        else
            ca_time2(nti) = large_value;
            ca_dist2(nti) = large_value;
        end

        nti = nti +1;

    end
end


%% Plot closest approach points
% Initialize figure
Moon_plotter(mu)

figure(1)
hold on

% Convert times to days
ca_time1_days = time_nd2day(ca_time1);
ca_time2_days = time_nd2day(ca_time2);

% Create scatter plot of closest approach points with time-based color
% sz = 36;
% scatter3(ca_point1(:,1), ca_point1(:,2), ca_point1(:,3), sz, ca_time1_days, 'filled');
% scatter3(ca_point2(:,1), ca_point2(:,2), ca_point2(:,3), sz, ca_time2_days, 'filled');

cb = colorbar;
combined_array = [ca_time1_days; ca_time2_days];
filtered_array = combined_array(combined_array < large_value/2);
ca_time_limits = [min(filtered_array), max(filtered_array)];

clim([ca_time_limits(1), ca_time_limits(2)]);
ylabel(cb,'Time since $\Delta V_A$ [days] ', 'interpreter','latex');


%% Plot the  minumum DV (1) / minimum time (2) / closest approach (3) trajectory
opt_mod = 1;

if opt_mod == 1
    % Find minimum DV trajectory
    [min_DV1, min_id1] = min(DV_tot1);
    [min_DV2, min_id2] = min(DV_tot2);
    if min_DV1 <= min_DV2
        X0_ca = ca_point1_0(min_id1,:);
        ca_time = ca_time1(min_id1);
        ca_time_days = ca_time1_days(min_id1);

        DVA = DVA_ca(min_id1);
        DVB = DVB_ca1(min_id1);
        DV_tot = DV_tot1(min_id1);

        DVA_angle = DVA_angle1(min_id1);
        DVB_angle = DVB_angle1(min_id1); 

        tau = ca_tau(min_id1);
    else
        X0_ca = ca_point2_0(min_id2,:);
        ca_time = ca_time2(min_id2);
        ca_time_days = ca_time2_days(min_id2);

        DVA = DVA_ca(min_id2);
        DVB = DVB_ca2(min_id2);
        DV_tot = DV_tot2(min_id2);

        DVA_angle = DVA_angle2(min_id2); 
        DVB_angle = DVB_angle2(min_id2); 

        tau = ca_tau(min_id2);
    end
end


ca_time_days = time_nd2day(ca_time);
[t_ca,X_ca]=ode89(@CR3BP_eom_Moon,[0, ca_time] ,X0_ca, options);

% Plot and Color of closest approach trajectory
cmap = colormap('parula');
zmap = linspace(ca_time_limits(1), ca_time_limits(2), length(cmap));
color_ca = interp1( zmap, cmap, ca_time_days);
ca_traj = plot3(X_ca(:,1),X_ca(:,2),X_ca(:,3), '-','color', color_ca, 'LineWidth', 2);

% Plot start and end point of orbit
color_j =  ['g', 'm', 'c', "#77AC30", "#4DBEEE","#EDB120", "#7E2F8E" ];
DV1_pt = scatter3(X_ca(1,1), X_ca(1,2), X_ca(1,3),       'o', 'filled', 'MarkerFaceColor', color_j(1), 'MarkerEdgeColor', 'k');
DV2_pt = scatter3(X_ca(end,1), X_ca(end,2), X_ca(end,3), 'o', 'filled', 'MarkerFaceColor', color_j(2), 'MarkerEdgeColor', 'k');


% Plot Halo orbit and RGT
orbitL2 = plot3(X_L2(:,1),X_L2(:,2),X_L2(:,3),'-','color','k','LineWidth', 2);

% Plot RGT
orbitRGT = plot3(X_RGT(:,1),X_RGT(:,2),X_RGT(:,3),'-','color','k','LineWidth', .1);

% Legend
legend([orbitL2, orbitRGT, ca_traj, DV1_pt, DV2_pt],  ['$' num2str(pq(1)) ':' num2str(pq(2)) '$ NRHO '],...
    ['$' num2str(n_cycle) '-$cycle RGT '], ...
    'Transfer orbit',...
    '$\Delta V_A$', '$\Delta V_B$',...
    'Location', 'northeast','interpreter', 'latex');

%title('Closest Approach Points');
% match_LaTeX_fonts(gcf)


%% Compute the theoretical lower bound for DV_B
Cj_u = Jacobi_constant_Moon(mu, X_ca(1,:));
Cj_RGT = Jacobi_constant_Moon(mu, X_RGT(1,:));
Delta_Cj = norm(Cj_u - Cj_RGT);

v_u = norm(X_ca(end,4:6));
v_RGT = norm(X_RGT(1,4:6)); %assuming the velocityis more or less constant along the RGT!

lb_DVB = Delta_Cj / sqrt(v_u^2 + v_RGT^2 + 2*v_u*v_RGT );


if opt_mod == 1 || opt_mod == 2
    % Delta V, A is the one leaving the NRHO, and B is the one for injection in the RGT
    vel_unit = 1.022*1e3; %[m/s]

    DV_tot_ms = DV_tot * vel_unit;  %[m/s]
    DV_A_ms = DVA * vel_unit;  %[m/s]
    DV_B_ms = DVB * vel_unit;  %[m/s]
    lb_DVB_ms = lb_DVB * vel_unit; %[m/s];

    fprintf('Total Delta V is %.2f m/s\n', DV_tot_ms);
    fprintf('Delta V_A is %.2f m/s\n', DV_A_ms);
    fprintf('Delta V_B is %.2f m/s\n', DV_B_ms);

    % Transfer time
    fprintf('Total duration of trasfer is %.2f days\n', ca_time_days);

    % DV thrust angles
    fprintf('First DV angle  is %.2f deg\n', DVA_angle);
    fprintf('Second DV angle is %.2f deg\n', DVB_angle);

    % Lower bound
    fprintf('Lower bound for Delta V_B is %.2f m/s\n', lb_DVB_ms);

    % Parametrized time along orbit, starting from 
    fprintf('tau = t/T is %.4f \n', tau);
end

T = table(round(pq), round(n_cycle), tau, incl_true, ca_time_days, DV_tot_ms, DV_A_ms, DV_B_ms, DVA_angle, DVB_angle);
table2LaTeX(T)


%min(DVB_angle1(DVB_angle1 > 0))
%min(DVB_angle2(DVB_angle2 > 0))
