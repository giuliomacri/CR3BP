%% Computes initial conditions for a polar orbit that completes n revolutions in time T
% in the 2BP with y0 = z0 = 0
% Orbit is circular by default, it can compute also an eccentric orbit (not sure its working)
%Longitude of the ascending node Omega in radians
% Remark: the orbit lies in the zx plane, with the z axis being the apsides line
function [X0] = polar_orbit_2BP(mu, n, T, e, Omega)

% Circular by default
if nargin <= 4
    Omega = 0;
    if nargin <= 3
        e = 0;
    end
end

% Single revolution time
T1 = T/n;

% Compute semi-major axis
a = (T1^2 * mu / (4*pi^2))^(1/3);

if nargin <= 3 || e == 0
    r = a;
    v = sqrt(mu*(2/r - 1/a));

    if Omega == 0
        X0 = [r, 0, 0, 0, 0, v];
    else
        X0 = [r*cos(Omega), r*sin(Omega), 0, 0, 0, v];
    end
else
    % True anomaly at z = 0
    nu = pi/2;
    
    r = a*(1 - e^2) / (1 + e*cos(nu)) * [sin(nu), 0, cos(nu)];
    v = sqrt(mu/a) * [-e+cos(nu), 0, sin(nu)];

    X0 = [r, v];
end

end
