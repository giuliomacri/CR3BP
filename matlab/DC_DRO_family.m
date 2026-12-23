%% Compute families of DRO orbit 

clear all
close all

global mu options

options=odeset('RelTol',1e-10,'AbsTol',1e-10);

%% Family computation
mu = 0.0121505856; %Earth-Moon

%% Initialize plot
lagrangian_plotter(mu,0); hold on

%% Initialize DRO

M = 1; % Number of orbits to compute

DRO_family = zeros(M,6); 
DRO_period = zeros(M,1);
DRO_Jacobi = zeros(M,1);
DRO_stab   = zeros(M,3);
DRO_alpha_beta   = zeros(M,2);


%% Initial value for DRO
newstart = 1;
if newstart == 1
    %(Moon circular orbit)
    %X0 = [9.8e-1	0.0	0.0	0.0  1.2e0	0.0];

    rguess = 1 * 1740/384400;
    xguess =  (1-mu) -  rguess;
    vguess = sqrt(mu/rguess);
    X0 = [rguess,	0.0,	0.0,	0.0,  vguess,	0.0];
else
    load("MOON/DRO_family.mat");
    newstart = length(DRO_family);
    X0 = DRO_family(newstart,:);
end


%% Strategy (1 = x0 fixed, 2 = z0 fixed)
fix_xz = 1; 

%% Choose max number of iterations, tolerance, correction coefficent
itmax = 10; tol = 1e-13;

for m = 1:M

familyStep = - 0.0008;     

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
DRO_family(m,:) = X0; 
DRO_period(m,:) = 2*tf;
DRO_stab(m,:) = stab;
DRO_alpha_beta(m,:)   = alpha_beta; 

%% EOM solve updated
T = 2*tf; %period of orbit
tspan = [0 T];
[tt,yy]=ode89(@CR3BP_eom,tspan,X0,options);

%% Jacobi constant (Eq. 14.71)
Cj = Jacobi_constant(mu, X0);
DRO_Jacobi(m,:) = Cj;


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
