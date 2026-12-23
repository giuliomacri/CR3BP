%% See Martin Lo paper on center manifold initial guess
function X0 = center_manifold_guess(w1,w3,k,L)

global mu

%% Lagrangian Points
f = @(x) -x + (1-mu)*(x+mu)/(norm(x+mu))^3 + (mu)*(x-1+mu)/(norm(x-1+mu))^3;

L1 = [fzero(f,0.85),0,0]; % check the initial guesses for fzero if you modify \mu
L2 = [fzero(f,1.15),0,0];
L3 = [fzero(f,-1),  0,0];
L4 = [0.5 - mu,   0.5*sqrt(3),0];
L5 = [0.5 - mu, - 0.5*sqrt(3),0];

if L == 1
    x = L1(1); y = L1(2); z = L1(3);
elseif L == 2
    x = L2(1); y = L2(2); z = L2(3);
elseif L == 3
    x = L3(1); y = L3(2); z = L3(3);
elseif L == 4
    x = L4(1); y = L4(2); z = L4(3);
elseif L == 5
    x = L5(1); y = L5(2); z = L5(3);
end

%% Uxx
x1 = -mu; x2 = 1-mu;
r1 = sqrt((x-x1)^2 + y^2 + z^2); r2 = sqrt((x-x2)^2 + y^2 + z^2);

%% Eq. 14.144 - 14.149
Uxx = 1 - (1-mu)/r1^3 - mu/r2^3 + 3*(1-mu)*(x - x1)^2/r1^5 + 3*mu*(x-x2)^2/r2^5;
Uyy = 1 - (1-mu)/r1^3 - mu/r2^3 + 3*((1-mu)/r1^5 + mu/r2^5)*y^2;
Uzz =   - (1-mu)/r1^3 - mu/r2^3 + 3*((1-mu)/r1^5 + mu/r2^5)*z^2;
Uxy = 3*( (1-mu)*(x-x1)/r1^5 + mu*(x-x2)/r2^5 )*y;
Uxz = 3*( (1-mu)*(x-x1)/r1^5 + mu*(x-x2)/r2^5 )*z;
Uyz = 3*( (1-mu)/r1^5 + mu/r2^5 )*y*z;

I3= eye(3); 
Zero = 0*I3;
K = [0 2 0; -2 0 0; 0 0 0];
G = [Uxx Uxy Uxz; Uxy Uyy Uyz; Uxz Uyz Uzz];

M = {Zero, I3; G, K}; M = cell2mat(M);

[V,D] = eigs(M);

% extract eigenvector associated to imaginary eigenvalues
idx = find(imag(diag(D)));
V = V(:, idx); 

w = k*[w1 conj(w1) w3 conj(w3)]; 

% sum_{i = 1}^4 w_i * e_i
X0 =  w(1)*V(:,1) + w(2)*V(:,2) + w(3)*V(:,3) + w(4)*V(:,4);

% L_i + sum_{i = 1}^4 w_i * e_i
X0 = [x, y, z, 0, 0, 0] + X0';

% for safety send to zero y, vx, vz
if L <= 3
    X0 = X0 .* [1 0 1 0 1 0];
end

end
