%% Compute families of DPO orbit
clear all
close all

global mu options

options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Family computation
mu = 0.0121505856; %Earth-Moon

%% Initialize plot
lagrangian_plotter(mu,0); hold on


%% Initialize DPO

M = 1500; % Number of orbits to compute
newstart = 238; %1 start from scratch, else restart family from breakpoint

if newstart == 1

    DPO_family = zeros(M,6);
    DPO_period = zeros(M,1);
    DPO_Jacobi = zeros(M,1);
    DPO_stab   = zeros(M,3);
    DPO_alpha_beta = zeros(M,2);

    %% Initial value for DPO
    %X0 = [1.0161	0	0	0	0.891529216421414	0]; %-direction limit
    X0 = [1.0635	0	0	0	0.378737857176173	0]; %+direction limit

else
    load("MOON/DPO_family.mat");
    X0 = DPO_family(newstart,:);
end

%% Strategy (1 = x0 fixed, 2 = z0 fixed)
fix_xz = 1;

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 10; tol = 1e-10;

for m = newstart:M

    if m <= 230
        familyStep =  -0.0002;
    else
        familyStep =  -0.0002/8;
    end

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

    fprintf('Orbit number: %d, iterations: %d\n', m, iter);
    DPO_family(m,:) = X0;
    DPO_period(m,:) = 2*tf;
    DPO_stab(m,:) = stab;
    DPO_alpha_beta(m,:)   = alpha_beta;

    %% EOM solve updated
    T = 2*tf; %period of orbit
    tspan = [0 T];
    [tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

    %% Jacobi constant (Eq. 14.71)
    Cj = Jacobi_constant(mu, X0);
    DPO_Jacobi(m,:) = Cj;

    %% Third body
    figure(1)
    plot3(yy(:,1),yy(:,2),yy(:,3),'linewidth',.5); hold on

    %% Next guess

    if fix_xz == 1
        X0 = X0 + [familyStep, 0,0,0,0,0];
    elseif fix_xz == 2
        X0 = X0 + [0, 0,familyStep,0,0,0];
    end

end
