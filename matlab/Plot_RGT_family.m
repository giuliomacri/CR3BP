%% Testing of Russel and Lara Moon RGT orbits A, B, C of the paper
% n_cycle is the number of cycles, n_cross = 2*n_cycle
% xi = (x, y, vx, vy, vz)

close all
clear all % clear without all causes issues with globals


global mu options C S RM GFE_nxm

load_config;
data_folder = config.folder;
%mu = config.mu;
%options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Choose family to load
GFE_nxm = [0];
n_cycle = 150;

if length(GFE_nxm) == 1
        load(fullfile(data_folder, sprintf('RGT_%d_%dx%d', n_cycle, GFE_nxm, GFE_nxm)));
    elseif length(GFE_nxm) == 2
        load(fullfile(data_folder, sprintf('RGT_%d_%dx%d', n_cycle, GFE_nxm(1), GFE_nxm(2))));
end


% Load L150Q1 model
[mu, RM, C, S] = load_LGM();

[x_E, x_M, x_com] = body_position_CR3BP(mu);

ode_tol = 1e-13;
options = odeset('RelTol',ode_tol,'AbsTol',ode_tol);


%% Choose inclination
incl_target = 70;

% Find RGT orbit close to target inclination
for j = 1: length(RGT_family(:,1))
    [a, e, RGT_incl(j,:), Omega, w, nu, r_mag] = cart2kep(RGT_family(j,:), mu);
end
RGT_incl = RGT_incl * 180/pi;
incl_diff = RGT_incl - incl_target;
[min_diff, ind] = min(abs(incl_diff));
incl_true = RGT_incl(ind);

%% Plot of orbits 
m = ind;
%m = 1%ceil(length(RGT_family(:,1)) / 4);
bif = [];
ghost = 0;


% figure(1)
Moon_plotter(mu);
family_plotter_Moon(RGT_family, RGT_Jacobi, RGT_period, m, ghost, bif)


%% Broucke diagram
max_range = length(RGT_period);
%broucke_str = ['Broucke diagram of $', num2str(n_cycle), '-$cycle RGT family'];
%Broucke_diagram(RGT_alpha_beta, RGT_Jacobi, max_range,broucke_str)

if length(RGT_Jacobi) > 1
%% Stability indices
% Log scale: 0 for linear, 1 for logaritmic
log_scale = 0;
stab_str = ['Stability indices of $', num2str(n_cycle), '-$cycle RGT family'];
stab_plotter_Moon(RGT_family, RGT_stab, RGT_Jacobi, max_range, log_scale, stab_str)

%% Period
period_str = ['Periods of $', num2str(n_cycle), '-$cycle RGT family'];
period_plotter_Moon(RGT_family, RGT_Jacobi, RGT_period, max_range, period_str)

end

%% Keplerian elements
kep_str = ['Orbital elements of a $', num2str(n_cycle), '-$cycle RGT orbit over one period '];
ecc_str = ['Eccentricity vector of a $', num2str(n_cycle), '-$cycle RGT'];
Kepler_plotter(RGT_family, RGT_Jacobi, RGT_period, m, kep_str, ecc_str)


if length(RGT_Jacobi) > 1
%% Table output
xyz = [1 2 4 5 6 7];
LaTeX_table_maker(xyz, bif, [RGT_family(1:max_range,:), RGT_incl(1:max_range,:)],...
                            RGT_period(1:max_range,:),...
                            RGT_Jacobi(1:max_range,:),  RGT_stab(1:max_range,:))
end


%% Plot Jacobi contant
T = RGT_period(m);
X0 = RGT_family(m,:);

Cj = RGT_Jacobi(m,:);

[tt,yy]=ode89(@CR3BP_eom_Moon,[0, T],X0,options);

for i = 1: length(yy)
    Cjyy(i) = Jacobi_constant_Moon(mu, yy(i,:));
end

Csb0 = max(Cjyy) - min(Cjyy);

fprintf('Maximum variation in Jacobi constant over one period is  Delta Cj = %e \n', Csb0)

figure
plot(tt, Cjyy)

xlabel('$t$','interpreter', 'latex');
ylabel('Jacobi constant','interpreter', 'latex');

match_LaTeX_fonts(gcf)

% Miss distance
d_RL = miss_distance(mu, yy);
