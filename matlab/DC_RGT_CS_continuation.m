%% Testing of Russel and Lara Moon RGT orbits A, B, C of the paper
% Recall: xi = (x, y, vx, vy, vz)
% Important parameters: n_cycle, GFE_nxm
% Important settings to check: new_guess, cont_family, ind, GFE_load, save_family

% Remark: CR3BP_eom_Moon uses persistent variables which creates issues when trying to modify GFE_nxm or C, S
close all
clear all

global mu options C S RM GFE_nxm

% Degree and order of gravity field expansion nxm, if only one number is given then m = n
GFE_nxm = [8];

if numel(GFE_nxm) == 1
    GFE_nxm(2) = GFE_nxm(1);
end

% Load Lunar gravity model
[mu, RM, C_orig, S_orig] = load_LGM;

[x_E, x_M, x_com] = body_position_CR3BP(mu);

%% Choose number of cycles n of RGT family
n_cycle = 300;

%% Important tolerance parameters and maximum iterations    
ode_tol    = 3e-14;                             % tolerance for ode89
tol_cross  = 1e-13;                             % tolerance for plane crossing in Poincare_finder.m
tstep      = 1e-5;                              % initial time step of myRK4 inside Poincare_finder.m: 1e-4 = 23 sec
itmax      = 10;                                % max iterations of DC scheme
tol_xi_pos = 1e-8;                              % tolerance of DC scheme wrt position: 1e-10 = 3.84 mm
tol_xi_vel = 1e-7;                              % tolerance of DC scheme wrt velocity: 1e-8  = 0.01 mm/sec
delta_Cj   = 1e-4;                              % step in Jacobi constant
epsilon    = 1e-4;                              % set epsilon in range [1e-6, 1e-4] as in R&L
max_delta_xi0 = 1e3;                            % maximum magnitude of Delta xi_0

options = odeset('RelTol',ode_tol,'AbsTol',ode_tol);

% Number of orbits to compute in the n cycle RGT family
M = 1;

% Time unit
T_unit =   375190.258663027 / 3600 / 24; %[days]
T = 2*pi; % base period

incl_target = 90;

%% Choose initial orbit from Polar guess or existing guess and whether to continue an existing family
new_guess = 0;
continue_family = 0;

% Circular polar orbit that completes n revolutions in time T
if new_guess == 1
    [X0] = polar_orbit_2BP(mu, n_cycle, T);

    % Initialize target Cj
    Cj_target = [];

    
    % Or load an existing guess from a precomputed family at index ind
    % You may want to specify a GFE_load value different from GFE_nxm
elseif new_guess == 0

    GFE_load = [0];

    if numel(GFE_load) == 1
      GFE_load(2) = GFE_load(1);
    end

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

    T  = RGT_period(ind);
    X0 = RGT_family(ind,:);

    % Initialize target Cj
    if isequal(GFE_load, GFE_nxm)
        Cj_target = RGT_Jacobi(ind,:);
    else
        Cj_target = [];
    end

    %[~, ~, incl, ~, ~, ~, ~] = cart2kep(X0, mu);

    fprintf('Differential correction will start from a precomputed %d-cycle RGT orbit, inclination = %.2f deg, at at nxm =  %d x %d \n',...
     n_cycle, incl_true,  GFE_load(1), GFE_load(2));

end

% Start new family (0) or continue (1) an existing one (also require that new_guess = 0)

if continue_family == 1 && new_guess == 0
    m0 = ind;
elseif continue_family == 0 || new_guess == 1
    m0 = 1;
    % Initialize
    mm = 1; %do not use M for ease
    RGT_family = zeros(mm,6);
    RGT_period = zeros(mm,1);
    RGT_Jacobi = zeros(mm,1);
    RGT_stab   = zeros(mm,3);
    RGT_alpha_beta = zeros(mm,2);
end


% Initialize stuff
bs = 10;
n_cross = 2*n_cycle; %number of cycles is twice the number of cycles!
kt = 1.1;
tspan = [0 kt*T];

% Initialize plot
Moon_plotter(mu); hold on

m = 1;


% Create cell with gravity fields of increasing complexity
GFE_nxm_values = cell(1, 2 * GFE_nxm(1)); % Preallocate cell array
GFE_nxm_values{1} = 0;     % Initialize the first value to 0
index = 2;
for ord = 2:GFE_nxm(1)
    GFE_nxm_values{index} = [ord 0]; 
    index = index + 1;
    if ord == GFE_nxm(1)
        for deg = 1 : GFE_nxm(1)
            GFE_nxm_values{index} = [ord deg];
            index = index + 1;
        end
    end
end


% Continuation along gravity field parameters to converge on RGT with Lunar gravity field
for coeff = [1e-3, 1e-2, 1e-1 : 1e-1 : 1]  
    
    %% very important to clear these functions as they use persistent variables inside for speed
    %clear CR3BP_eom_Moon STM_Moon legendre_Pnm Jacobi_constant_Moon
    clear functions  

    C = coeff * C_orig;
    S = coeff * S_orig;

    fprintf('Parametric continuation at coeff =  %.2f  \n', coeff);

    
    % remove Jacobi constraint
    Cj_target = [];

    %% Integrate and find (2n)^th crossing with xy plane
    plane = [0 0 1 0]; % xy plane: z = 0
    [tt,yy]=ode89(@CR3BP_eom_Moon,[0, kt*T], X0, options);

    ind_tn = Poincare_counter(plane, n_cross, yy);
    [tf_partial, Xtf] = Poincare_finder_Moon(yy(ind_tn(n_cross)-bs,:), plane, tspan, tstep, tol_cross);
    tf = tf_partial + tt(ind_tn(n_cross)-bs);

    %% Differential correction

    % Initialize
    iter = 0; delta_xi0 = ones(5,1); delta_xi0_old = 1e3;

    while  (iter < itmax) && (norm(delta_xi0(1:2)) > tol_xi_pos) && (norm(delta_xi0(3:end)) > tol_xi_vel)
        [delta_xi0, stab, alpha_beta] = diff_corrector_SVD_Moon(tf, X0, Cj_target, epsilon);

        % Scale correction if too large as suggested in R&L
        if norm(delta_xi0) > max_delta_xi0
            delta_xi0 = delta_xi0/norm(delta_xi0) * max_delta_xi0;

             warning('DC scale correction used');
        end
  
        if norm(delta_xi0) < 10 * norm(delta_xi0_old) % exclude case of DC not converging
            delta_X0 = [delta_xi0(1), delta_xi0(2), 0, delta_xi0(3), delta_xi0(4), delta_xi0(5)];
            X0 = X0 + delta_X0;

            delta_xi0_old = delta_xi0;
        else
            warning('DC scheme did not converge');
            break          
        end

        % delta_X0 = [delta_xi0(1), delta_xi0(2), 0, delta_xi0(3), delta_xi0(4), delta_xi0(5)];
        % X0 = X0 + delta_X0;


        % Integrate the updated initial condition and find the new time of the (2n)^th crossing
        [tt,yy]=ode89(@CR3BP_eom_Moon,[0, kt*T], X0, options);
        warn = 1;
        ind_tn = Poincare_counter(plane, n_cross, yy, warn);

        if length(ind_tn) < n_cross
            break
        end
        [tf_partial, Xtf] = Poincare_finder_Moon(yy(ind_tn(n_cross)-bs,:), plane, tspan, tstep, tol_cross);
        tf = tf_partial + tt(ind_tn(n_cross)-bs);

        % Corrected period
        T = tf;

        iter = iter + 1;

        fprintf('Iteration: %d, Orbit number: %d\n', iter, m);
    end


    Cj_X0 = Jacobi_constant_Moon(mu, X0);

    RGT_family(m,:) = X0;
    RGT_period(m,:) = T;
    RGT_stab(m,:)   = stab;
    RGT_Jacobi(m,:) = Cj_X0;
    RGT_alpha_beta(m,:)  = alpha_beta;


    % Compute and plot converged solution over k periods
    k = 1;
    [tt,yy]=ode89(@CR3BP_eom_Moon,[0, k*T],X0,options);

    figure(1)
    plot3(yy(:,1),yy(:,2),yy(:,3),'linewidth',.5); hold on

    % Plot start and end point of orbit
    color_j =  ['g', 'm', 'c', "#77AC30", "#4DBEEE","#EDB120", "#7E2F8E" ];

    scatter3(yy(1,1), yy(1,2), yy(1,3), 'o', 'filled', 'MarkerFaceColor', color_j(1), 'MarkerEdgeColor', 'k');
    scatter3(yy(end,1), yy(end,2), yy(end,3), 'o', 'filled', 'MarkerFaceColor', color_j(2), 'MarkerEdgeColor', 'k');

    % Miss distance check
    d_RL = miss_distance(mu, yy, Cj_target);

end


% Save family to .mat file
save_family = 0;

if save_family == 1
    filename = sprintf('RGT_%d_%dx%d', n_cycle, GFE_nxm(1), GFE_nxm(2));
    save(fullfile('MOON', filename), 'RGT_alpha_beta', 'RGT_family', 'RGT_Jacobi', 'RGT_period', 'RGT_stab', 'n_cycle', 'GFE_nxm');
end
