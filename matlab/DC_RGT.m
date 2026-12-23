%% Testing of Russel and Lara Moon RGT orbits A, B, C of the paper
% Recall: xi = (x, y, vx, vy, vz)
% Important parameters: n_cycle, GFE_nxm
% Important settings to check: new_guess, cont_family, ind, GFE_load, save_family
% Remark: CR3BP_eom_Moon, STM_Moon uses persistent variables for speed which creates issues when trying to modify GFE_nxm or C, S
%         hence "clear CR3BP_eom_Moon" is needed

close all
clear all  % clear without "all" causes issues with globals

global mu RM C S GFE_nxm options

load_config;

% Degree and order of gravity field expansion nxm, if only order is given then m = n
GFE_nxm = [0];


if strcmp(config.folder, 'MOON')
    % Load Lunar gravity model
    [mu, RM, C, S] = load_LGM;
else
    mu = config.mu;
    RM = config.r2 / config.d;
    
    GFE_nxm = 0;
end

if numel(GFE_nxm) == 1
    GFE_nxm(2) = GFE_nxm(1);
end

T_unit =  config.period / 300/24/ (2*pi); %[days]
%T_unit =   375190.258663027 / 3600 / 24; %[days]

[x_E, x_M, x_com] = body_position_CR3BP(mu);

%% Period of a single cycle i.e., of polar two body guess (only 2pi works atm dunno why)
T_fraction = (2*pi);

%% Number of orbits to compute in the n cycle RGT family
M = 1;

%% Choose number of cycles n of RGT family
n_cycle = 60;

%% Important tolerance parameters and maximum iterations
rel_tol    = 3e-12; abs_tol = 1e-12;            % tolerance for ode89
tol_cross  = 1e-11;                             % tolerance for plane crossing in Poincare_finder.m
tstep      = 1e-6;                              % initial time step of myRK4 inside Poincare_finder.m: 1e-6 = 0.23 sec
itmax      = 2;                                 % max iterations of DC scheme
tol_xi_pos = 1e-10;                             % tolerance of DC scheme wrt position: 1e-10 = 3.84 mm
tol_xi_vel = 1e-10;                             % tolerance of DC scheme wrt velocity: 1e-8  = 0.01 mm/sec
delta_Cj   = -1e-4;                             % step in Jacobi constant
epsilon    = 1e-5;                              % set epsilon in range [1e-6, 1e-4] as in R&L 
max_delta_xi0 = 1e3;                            % maximum magnitude of Delta xi_0

options = odeset('RelTol',rel_tol,'AbsTol',abs_tol);

%for testing only
if itmax == 0, stab = zeros(1,3); alpha_beta = zeros(1,1); end


%T = 2*pi; % base period


%% Choose initial orbit from Polar guess or existing guess and whether to continue an existing family
new_guess = 1;
continue_family = 0;
incl_target = 90;


% Polar orbit that completes n revolutions in time T
if new_guess == 1
    

    %% Fractional periods
    %specify period of RGT in terms of fractions of 2*pi, i.e. the orbital period of the system
    T = T_fraction; 

    [X0] = polar_orbit_2BP(mu, n_cycle, T);

    % Initialize target Cj 
    Cj_target = [];

    fprintf('Differential correction will start from a %d-cycle two-body polar orbit initial guess \n', n_cycle);

% Start from DRO orbit (NOT WORKING YET)
elseif new_guess == 2
    %load("DRO_family.mat"); k = 47; step = 0.005/5;
    
    T_target = 2*pi/n_cycle;

    [X0, T_DRO] = period_DC_family(T_target, [], 'DRO');
   
    [vs, vu, D, phi_T] = manifold_eig(T, X0);

    [V_full, D_full] = eigs(phi_T);

    X0(6) = X0(6) - 1e-4;
 
    if length(D) == 2
        fprintf('P.O. has 1 unstable/stable pair of eigenvalues: D = %.2f, 1/D = %.2f  \n', D(2), D(1));
    elseif length(D) == 4
        fprintf('P.O. has 2 unstable/stable pairs of eigenvalues: D1 = %.2f, 1/D1 = %.2f D2 = %.2f, 1/D2 = %.2f \n', D(4), D(1), D(3), D(2));
    end

    %tspan_lin = linspace(0,T_DRO,5e3);
    %[t_Li,X_Li]=ode89(@CR3BP_eom,tspan_lin,X0,options);


    % Initialize target Cj 
    Cj_target = [];
    m0 = 1;

% Or load an existing guess from a precomputed family at index ind
% You may want to specify a GFE_load value different from GFE_nxm
elseif new_guess == 0
    
    %GFE_load = 0; 
    GFE_load = GFE_nxm; 

    if numel(GFE_load) == 1
      GFE_load(2) = GFE_load(1);
    end


    if length(GFE_load) == 1
            filename = sprintf('RGT_%d_%dx%d', n_cycle, GFE_load, GFE_load);
    elseif length(GFE_load) == 2
            filename = sprintf('RGT_%d_%dx%d', n_cycle, GFE_load(1), GFE_load(2));
    end
    
    load(fullfile(config.folder, filename),'-regexp','^(?!GFE_nxm$).')
 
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


    [~, ~, incl, ~, ~, ~, ~] = cart2kep(X0, mu);

    fprintf('Differential correction will start from a precomputed %d-cycle RGT orbit, inclination = %.2f deg, at at nxm =  %d x %d \n',...
          n_cycle, incl/pi*180,  GFE_load(1), GFE_load(2));
end

% Start new family (0) or continue (1) an existing one (also require that new_guess = 0)

if continue_family == 1 && new_guess == 0
    m0 = ind; 
elseif continue_family == 0 || new_guess == 1
    m0 = 1;
    % Initialize
    a = 1; %do not use M for ease
    RGT_family = zeros(a,6);
    RGT_period = zeros(a,1);
    RGT_Jacobi = zeros(a,1);
    RGT_stab   = zeros(a,3);
    RGT_alpha_beta = zeros(a,2);
end

% Overwrite everything and use Russel and Lara guess B
RL = 0;
if RL == 1 && (n_cycle == 73 || n_cycle == 328)
    fprintf('Guess from RL paper is taken \n')
    if n_cycle == 73 
        X0 = [-7.660645625403E-03, 5.028162133106E-03, 0, 1.327777508469E-01, -9.233621714500E-01, 9.132878998189E-01];
        %T = 2.676187032099E01 / T_unit; 
         Cj_target = [];
    elseif n_cycle == 328
        X0 = [-4.498948742093E-03, -1.731769313131E-03, 0, -6.203996010078E-02, 7.000280770869E-02, 1.588813067177];
        %T = 2.735409767795E01 / T_unit;
         Cj_target = [];
    end
end

% Initialize stuff
bs = 10;
n_cross = 2*n_cycle; %number of cycles is twice the number of cycles!
kt = 1.1;
tspan = [0 kt*T];

%% Integrate and find (2n)^th crossing with xy plane
plane = [0 0 1 0]; % xy plane: z = 0
[tt,yy]=ode89(@CR3BP_eom_Moon,[0, kt*T], X0, options); 

ind_tn = Poincare_counter(plane, n_cross, yy);
[tf_partial, Xtf] = Poincare_finder_Moon(yy(ind_tn(n_cross)-bs,:), plane, tspan, tstep, tol_cross);
tf = tf_partial + tt(ind_tn(n_cross)-bs);

% Initialize plot
Moon_plotter(mu); hold on    

if length(GFE_nxm) == 1
    fprintf('Differential correction will be performed at nxm =  %d x %d \n', GFE_nxm(1), GFE_nxm(1));
elseif length(GFE_nxm) == 2
    fprintf('Differential correction will be performed at nxm =  %d x %d \n', GFE_nxm(1), GFE_nxm(2));
end

%% Differential correction
flag = 0;

for m = m0 : M   

    % Initialize
    iter = 0; delta_xi0 = ones(5,1); delta_xi0_old = 1e3;

    while  (iter < itmax) && (norm(delta_xi0(1:2)) > tol_xi_pos) && (norm(delta_xi0(3:end)) > tol_xi_vel)
        if iter == 0 && ~isempty(Cj_target)
            predictor = 1;
            [delta_xi0, stab, alpha_beta] = diff_corrector_SVD_Moon(tf, X0, Cj_target, epsilon, predictor);
        else
            [delta_xi0, stab, alpha_beta] = diff_corrector_SVD_Moon(tf, X0, Cj_target, epsilon);
        end

        % Scale correction if too large as suggested in R&L
        if norm(delta_xi0) > max_delta_xi0
            delta_xi0 = delta_xi0/norm(delta_xi0) * max_delta_xi0;

            warning('DC scale correction used');
        end
        
        % Update initial conditions
        if norm(delta_xi0) < 10 * norm(delta_xi0_old) % exclude case of DC not converging
            delta_X0 = [delta_xi0(1), delta_xi0(2), 0, delta_xi0(3), delta_xi0(4), delta_xi0(5)];
            X0 = X0 + delta_X0;

            delta_xi0_old = delta_xi0;
        else
            warning('DC scheme did not converge');
            break
        end
        
        % % Update initial conditions (without convergence check)
        % delta_X0 = [delta_xi0(1), delta_xi0(2), 0, delta_xi0(3), delta_xi0(4), delta_xi0(5)];
        % X0 = X0 + delta_X0;

        % Integrate the updated initial condition and find the new time of the (2n)^th crossing
        [tt,yy]=ode89(@CR3BP_eom_Moon,[0, kt*T], X0, options);
        warn = 1;
        ind_tn = Poincare_counter(plane, n_cross, yy, warn);

        if length(ind_tn) < n_cross && T == 2*pi
            flag = 1;
            break
        end

        [tf_partial, Xtf] = Poincare_finder_Moon(yy(ind_tn(n_cross)-bs,:), plane, tspan, tstep, tol_cross);
        tf = tf_partial + tt(ind_tn(n_cross)-bs);

        % Corrected period
        T = tf;

        iter = iter + 1;
        
        fprintf('Iteration: %d, Orbit number: %d\n', iter, m);
    end

    if flag == 1  && T == 2*pi
        warning('DC scheme alted due to incorrect number of crossings');
        break
    end
  
    Cj_X0 = Jacobi_constant_Moon(mu, X0);
    RGT_family(m,:) = X0;
    RGT_period(m,:) = T;
    RGT_stab(m,:)   = stab;
    RGT_Jacobi(m,:) = Cj_X0;
    RGT_alpha_beta(m,:)  = alpha_beta;

    % Compute and plot converged solution over k periods
    k = 1;%/n_cycle;
    [tt,yy]=ode89(@CR3BP_eom_Moon,[0, k*T],X0,options);

    figure(1)
    plot3(yy(:,1),yy(:,2),yy(:,3),'linewidth',.5); hold on

    % Plot start and end point of orbit
    color_j =  ['g', 'm', 'c', "#77AC30", "#4DBEEE","#EDB120", "#7E2F8E" ];

    scatter3(yy(1,1), yy(1,2), yy(1,3), 'o', 'filled', 'MarkerFaceColor', color_j(1), 'MarkerEdgeColor', 'k');
    scatter3(yy(end,1), yy(end,2), yy(end,3), 'o', 'filled', 'MarkerFaceColor', color_j(2), 'MarkerEdgeColor', 'k');

    % Check miss distance d as in R&L
    d_RL(m,:) = miss_distance(mu, yy, Cj_target);

    % Updated target Cj
    Cj_target = Cj_X0 + delta_Cj;
end

% Save family to .mat file
save_family = 0;

if save_family == 1
    filename = sprintf('RGT_%d_%dx%dha', n_cycle, GFE_nxm(1), GFE_nxm(2));
    save(fullfile(config.folder, filename), 'RGT_alpha_beta', 'RGT_family', 'RGT_Jacobi', 'RGT_period', 'RGT_stab', 'n_cycle', 'GFE_nxm', 'T');
end
