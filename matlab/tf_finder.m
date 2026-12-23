function [tf, Xtf] = tf_finder(X0, fix_xz)

if fix_xz == 4 || fix_xz == 6
    cross = 3; %find crossing with xy plane i.e. z = 0
else
    cross = 2; %find crossing with xz plane, i.e. y = 0
end

%% EOM solve
T = 30; tstep = 1e-4;
tspan = [0 T];
[tf,Xtf] = myRK4(@CR3BP_eom,tspan,X0,tstep,cross);
while abs(Xtf(cross)) > 1e-11 
    tstep = .1*tstep;
    [tf_partial,Xtf] = myRK4(@CR3BP_eom,tspan,Xtf,tstep,cross);
    tf = tf + tf_partial;
end

function [tf,Xtf] = myRK4(f,tspan,z,h,cross)

%f is the function handle to integrate
%tspan = [ti,tf] is the time interval
%h is the (constant) time step
%N is the total number of time steps
%z in output is the solution vector expressed as an Nxm matrix
%z in input is the 1xm vector containing the initial conditions


N = ceil((tspan(2)-tspan(1))/h);

n = 1; flag = 0; 
t(1) = 0;
while (n < N) && (flag == 0)

		k1 = h*f(t,         z)';
		k2 = h*f(t + 0.5*h, z + k1/2)';
		k3 = h*f(t + 0.5*h, z + k2/2)';
		k4 = h*f(t,         z + k3)';
        z_old = z;
        z = z + (k1 + 2*k2 + 2*k3 + k4)/6;
        t = h*(n);
        sign_check = sign(z_old(cross) * z(cross));
        if sign_check < 0
             flag = 1;
             tf = h*(n-1); Xtf = z_old;
        end
        n = n+1;
end
if n == N
    tf = h*(n-1); Xtf = z_old;
end
