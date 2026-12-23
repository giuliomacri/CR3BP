%% Compute L_i Halo orbit at specified period constant
% Output: Initial condition X0_Cj, Period T_Cj and actual value of period constant CJ_True
%WARNING: as it is may not work with L1 Halo because the period is not monotone along the L1  Halo family

function [X0_T, T_true, Cj, stab] = period_DC_family(T_target, L, family)

%disp(['Differential correction of L', num2str(L), ' Halo orbit at T = ', num2str(T_target),' started'])

global mu options

ode_tol = 1e-13;
options=odeset('RelTol',ode_tol,'AbsTol',ode_tol);

%% Finds the indices of the rows with the closest period constants in the
% Halo_period1 and Halo_period2 column arrays

if strcmp(family,'Halo')
    if L == 1
        load("MOON/Halo_family_north_L1.mat");
    elseif L == 2
        load("MOON/Halo_family_north_L2.mat");
    end
    X_family = Halo_family;
    X_period = Halo_period;
elseif strcmp(family,'DRO')
    load("MOON/DRO_family.mat");
    X_period = DRO_period;
    X_family = DRO_family;
else
    error('Invalid family input string')
end

% Calculate the absolute difference between the period constant and each value in the Halo_period array
diff = X_period - T_target;

%% Find the closest index from above and below
positive_values = diff(diff > 0); % extract positive values
smallest_positive = min(positive_values); % find smallest positive value
smallest_positive_idx = find(diff == smallest_positive, 1);  %C_guess > Cj

negative_values = diff(diff < 0); % extract negative values
largest_negative = max(negative_values); % find largest negative value
largest_negative_idx = find(diff == largest_negative, 1); %C_guess < Cj

%% REMARK: direction of lower Cj is negative for L1, L3 and positive for L2
familystep = X_family(largest_negative_idx,1) - X_family(smallest_positive_idx,1);

%Bisection
familystep = familystep/2;

X0 = X_family(smallest_positive_idx,:); %The closest orbit to target Cj from above
X0 = X0 + [familystep, 0,0,0,0,0]; % First Guess at lower Cj

%% Strategy (1 = x0 fixed, 2 = z0 fixed)
fix_xz = 1;

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 10; tol = 1e-10;

Mmax = 100;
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
    T_check = 2*tf; 

    toll_T = 1e-6;

    if abs(T_check - T_target) < toll_T

        X0_T = X0;
        T_true  = T_check;
        break

        %% Next guess
    elseif T_check > T_target

        familystep = familystep/2;
        X0 = X0 + [familystep, 0,0,0,0,0];

    elseif T_check < T_target

        familystep = familystep/2;
        X0 = X0 + [-familystep, 0,0,0,0,0];

    end

end

Cj = Jacobi_constant(mu,X0);
stab = stab_index(T_true, X0, 1);

disp(['Differential correction of ', family, '  orbit at T = ', num2str(T_target),...
         ' completed in ', num2str(m), ' iterations with tol = ', num2str(toll_T)])
