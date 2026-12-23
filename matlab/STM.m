%% Find state transition matrix \phi at time tf
function [Xtf, Phi] = STM(tf, X0)

% Persistent variables instead of globals for speed
persistent mu options

% Check if the persistent variables are empty
if isempty(mu)
    [mu, ~, ~, ~, ~, options] = auxiliary_global_fun;
end

%global mu options

tspan = [0 tf];
I6 = eye(6); I6_1D = reshape(I6,1,[]);

X0_phi0 = [X0, I6_1D];

[~,x_phi]=ode89(@rhs_x_phi,tspan,X0_phi0,options);
Phi = reshape(x_phi(end,7:end),[6,6]);
Xtf = x_phi(end,1:6);


%% Building the r.h.s of Eq. 14.188
function rhs_x_phi = rhs_x_phi(~, X_phi)

X = X_phi(1:6);
Phi = X_phi(7:end);
rhs_x = CR3BP_eom(0,X);
x = X(1); y = X(2); z = X(3);

x1 = -mu; x2 = 1-mu;
r1 = sqrt((x-x1)^2 + y^2 + z^2); r2 = sqrt((x-x2)^2 + y^2 + z^2);

% Eq. 14.144 - 14.149
Uxx = 1 - (1-mu)/r1^3 - mu/r2^3 + 3*(1-mu)*(x - x1)^2/r1^5 + 3*mu*(x-x2)^2/r2^5;
Uyy = 1 - (1-mu)/r1^3 - mu/r2^3 + 3*((1-mu)/r1^5 + mu/r2^5)*y^2;
Uzz =   - (1-mu)/r1^3 - mu/r2^3 + 3*((1-mu)/r1^5 + mu/r2^5)*z^2;
Uxy = 3*( (1-mu)*(x-x1)/r1^5 + mu*(x-x2)/r2^5 )*y;
Uxz = 3*( (1-mu)*(x-x1)/r1^5 + mu*(x-x2)/r2^5 )*z;
Uyz = 3*( (1-mu)/r1^5 + mu/r2^5 )*y*z;

I3= eye(3);
Zero = zeros(3);
Omega = [0 2 0; -2 0 0; 0 0 0];
G = [Uxx Uxy Uxz; Uxy Uyy Uyz; Uxz Uyz Uzz];

% 14.189
A = [Zero, I3; G, Omega];

Phi = reshape(Phi,[6,6]);
rhs_phi = A*Phi;
rhs_phi = reshape(rhs_phi,[36,1]);
rhs_x_phi = [rhs_x; rhs_phi];

end


end
