%% Equations of motion in the CR3BP synodic frame
function f = CR3BP_eom(~, X)

% Persistent variables instead of globals for speed
persistent mu 

% Check if the persistent variables are empty
if isempty(mu)
    [mu, ~, ~, ~, ~, ~] = auxiliary_global_fun;
end

%global mu

f = zeros(length(X),1); 

x =  X(1);  y = X(2);  z = X(3);
vx = X(4); vy = X(5); vz = X(6);

x1 = -mu; x2 = 1-mu;

%% Eq. 14.61, 14.62

r1 = sqrt((x-x1)^2 + y^2 + z^2);
r2 = sqrt((x-x2)^2 + y^2 + z^2);

f(1) = vx;
f(2) = vy;
f(3) = vz;

f(4) =   2*vy + x - (1-mu)*(x - x1)/r1^3 - mu*(x - x2)/r2^3;
f(5) = - 2*vx + y - (1-mu)*y/r1^3 - mu*y/r2^3;
f(6) =            - (1-mu)*z/r1^3 - mu*z/r2^3;

end
