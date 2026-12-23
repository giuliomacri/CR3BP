%% Orbital elements wrt Moon, EM orbital plane, see Curtis p.191
% a:     semi-major axis
% e_mag: magnitude of eccentricity vector
% i:     inclination
% Omega: longitude of ascending node
% w:     argument of pericenter
% nu:    true anomaly
% r:     distance from center

function [a, e, i, Omega, w, nu, r_mag] = cart2kep(X, mu)

R = X(1:3);
V = X(4:6);

if nargin ==  1
    global mu
end

% Magnitude of position and velocity
r_mag = norm(R);
v_mag = norm(V);

% Specific angular momentum
h = cross(R, V);
h_mag = norm(h);

% Eccentricity vector
e_vec = (1/mu) * ((v_mag^2 - mu/r_mag) * R - dot(R, V) * V); 
e = norm(e_vec);

% Semi-major axis
a = -mu/2 / (v_mag^2/2 - mu/r_mag);

% Inclination
i = acos(h(3)/h_mag);

% Node line
K = [0, 0, 1];
N = cross(K, h); 

% Longitude of ascending node
Omega = acos(N(1)/norm(N));
if N(2) < 0
    Omega = 2*pi - Omega;
end

% Argument of periapsis
w = acos(dot(N, e_vec)/(norm(N) * e));
if e_vec(3) < 0
    w = 2*pi - w;
end

% True anomaly
nu = acos(dot(e_vec, R)/(e * r_mag));
if dot(R, V) < 0 % radial velocity
    nu = 2*pi - nu;
end

% Eccentric anomaly 
%E = 2 * atan(sqrt((1-e)/(1+e)) * tan(nu/2));

end
