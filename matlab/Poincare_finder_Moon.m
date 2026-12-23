%% Similar to Poincare_finder but for use with CR3BP_eom_Moon
% Takes in input the number of desired crossings, as well as the plane
% of eq. ax + by + cz = d, given as [a, b, c, d].

function [tf, Xtf] = Poincare_finder_Moon(X0, plane, tspan, tstep, tol_cross)

% Only works with 1 crossing
n_cut = 1;

% Minimum time step
tol_time = 1e-11;


if tspan(end) < tspan(1)
    tstep = - abs(tstep);
else
    tstep = abs(tstep);
end
base_step = tstep;

tf = zeros(n_cut, 1);
Xtf = zeros(n_cut, 6);

for i = 1:n_cut
    [tf,Xtf] = myRK4_Poincare(@CR3BP_eom_Moon,tspan,X0,tstep,plane);

    while abs(plane_intersect(Xtf, plane)) > tol_cross  && abs(tstep) > tol_time  
        %abs(plane_intersect(Xtf, plane)) % uncomment to check convergence

        tstep = .1*tstep;
        [tf_partial,Xtf] = myRK4_Poincare(@CR3BP_eom_Moon,tspan,Xtf,tstep,plane);
        tf = tf + tf_partial;
    end

    if i == 1
        tf(i) = tf;
    else
        tf(i) = tf(i-1) + tf;
    end

    Xtf(i, :) = Xtf;
    X0 = Xtf; % update initial conditions for next crossing
    tstep = base_step; %reset time step

end

end


%% Auxiliary functions
function [tf,Xtf] = myRK4_Poincare(f,tspan,X,h,plane)

%f is the function handle to integrate
%tspan = [ti,tf] is the time interval
%h is the (constant) time step
%z in output is the solution vector expressed as an Nxm matrix
%z in input is the 1xm vector containing the initial conditions

N = abs(ceil((tspan(end)-tspan(1))/h));

n = 1; flag = 0;
t(1) = 0;
while (n < N) && (flag == 0)

    k1 = h*f(t,         X)';
    k2 = h*f(t + 0.5*h, X + k1/2)';
    k3 = h*f(t + 0.5*h, X + k2/2)';
    k4 = h*f(t,         X + k3)';
    X_old = X;
    X = X + (k1 + 2*k2 + 2*k3 + k4)/6;
    t = h*(n);

    % check for intersection with the given plane
    intersect_check = plane_intersect(X_old, plane) * plane_intersect(X, plane);
    if  intersect_check < 0 
        flag = 1;
        tf = h*(n-1); Xtf = X_old;
    end

    n = n+1;
end

if n == N
    tf = h*(n-1); Xtf = X_old;
end

end


function dist = plane_intersect(X, plane)
% Given a state vector X and a plane specified by its equation ax + by + cz = d,
% returns the signed distance between X and the plane. If X lies on the plane,
% the distance is zero. If X is below the plane, the distance is negative.
% If X is above the plane, the distance is positive.
a = plane(1);
b = plane(2);
c = plane(3);
d = plane(4);
x = X(1);
y = X(2);
z = X(3);
dist = a*x + b*y + c*z - d;
end
