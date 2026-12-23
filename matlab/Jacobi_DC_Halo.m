%% Compute L_i Halo orbit at specified Jacobi constant
% Output: Initial condition X0_Cj, Period T_Cj and actual value of Jacobi constant CJ_True
function [X0_Cj, T_Cj, Cj_True] = Jacobi_DC_Halo(Cj_target, L, NS)

%disp(['Differential correction of L', num2str(L), ' Halo orbit at Cj = ', num2str(Cj_target),' started'])

global mu options

load_config;
data_folder = config.folder;
mu = config.mu;

options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Finds the indices of the rows with the closest Jacobi constants in the
% Halo_Jacobi1 and Halo_Jacobi2 column arrays

if L == 1
    load(fullfile(data_folder, "Halo_family_north_L1.mat")); 
    %load("Halo_family_north_L1.mat");
elseif L == 2
    load(fullfile(data_folder, "Halo_family_north_L2.mat")); 
    %load("Halo_family_north_L2.mat");
end

if nargin <= 2
    NS = 1;
end

if NS == 2
    Halo_family = symmetries_CR3BP(Halo_family, 1);
end

% Calculate the absolute difference between the Jacobi constant and each value in the Halo_Jacobi array
diff = Halo_Jacobi - Cj_target;

%% Find the closest index from above and below

positive_values = diff(diff > 0); % extract positive values
smallest_positive = min(positive_values); % find smallest positive value
smallest_positive_idx = find(diff == smallest_positive, 1);  %C_guess > Cj

negative_values = diff(diff < 0); % extract negative values
largest_negative = max(negative_values); % find largest negative value
largest_negative_idx = find(diff == largest_negative, 1); %C_guess < Cj

%% REMARK: direction of lower Cj is negative for L1, L3 and positive for L2
familystep = Halo_family(largest_negative_idx,1) - Halo_family(smallest_positive_idx,1);

%Bisection
familystep = familystep/2;

X0 = Halo_family(smallest_positive_idx,:); %The closest orbit to target Cj from above
X0 = X0 + [familystep, 0,0,0,0,0]; % First Guess at lower Cj

%% Strategy (1 = x0 fixed, 2 = z0 fixed)
fix_xz = 1;

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 10; tol = 1e-10;

Mmax = 50;
for m = 1: Mmax

    %% First solve
    [tf, Xtf] = tf_finder(X0, fix_xz);

    %% Updated initial conditions
    delta_x0 = 1; delta_vy0 = 1; delta_z0 = 1;
    iter = 0;
    while  (iter < itmax) && ((abs(delta_x0) > tol) || (abs(delta_z0) > tol) || (abs(delta_vy0) > tol))
        [delta_x0, delta_z0, delta_vy0, delta_vz0, stab, alpha_beta] = diff_corrector(tf, X0, fix_xz);
        X0 = X0 + [delta_x0, 0, delta_z0, 0, delta_vy0, 0];
        [tf, Xtf] = tf_finder(X0, fix_xz);
        iter = iter + 1;
    end

    %% Period of orbit
    T = 2*tf; 

    %% Jacobi constant (Eq. 14.71)
    Cj_check = Jacobi_constant(mu, X0);

    toll_Cj = tol;
    if abs(Cj_check - Cj_target) < toll_Cj
        X0_Cj = X0;
        T_Cj  = T;
        Cj_True = Cj_check;
        break

        %% Next guess
    elseif Cj_check > Cj_target

        familystep = familystep/2;
        X0 = X0 + [familystep, 0,0,0,0,0];

    elseif Cj_check < Cj_target

        familystep = familystep/2;
        X0 = X0 + [-familystep, 0,0,0,0,0];

    end

    

end

disp(['Differential correction of L', num2str(L),...
    ' Halo orbit at Cj = ', num2str(Cj_target),' completed in ', num2str(m), ' iterations with tol = ', num2str(toll_Cj)])
