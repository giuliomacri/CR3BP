%% Performs the differential correction of the orbit given X0, tf and the target Jacobi constant as in R&L
% R&L is Russel and Lara - Long-Lifetime Lunar Repeat Ground Track Orbits (2007)
% Notation: xi = (x y vx vy vz)
% epsilon should be in range [1e-6, 1e-4] as in R&L 

function [delta_xi0, stab, alpha_beta] = diff_corrector_SVD_Moon(tf, X0, Cj_target, epsilon, predictor)

global mu 

if nargin <= 4
    predictor = 0;
end

[Xtf, Phi] = STM_Moon(tf, X0);

f = CR3BP_eom_Moon(0,Xtf);
vx = f(1); vy = f(2); vz = f(3);
ax = f(4); ay = f(5); az = f(6);

% Jacobi constant of the uncorrected trajectory
Cj = Jacobi_constant_Moon(mu,X0);

% R&L eq.7
xif = Xtf; xif(3) = [];
xi0 = X0; xi0(3) = [];

% if Cj_target is empty we need to remove the relative constraint
if ~isempty(Cj_target)
    K = [xif - xi0, Cj - Cj_target]';
elseif isempty(Cj_target)
    K = (xif - xi0)';
end

% Predictor
if predictor == 1 &&  ~isempty(Cj_target)
    K = [0, 0, 0, 0, 0, Cj - Cj_target]';
end

phi_neq33 = Phi;
phi_neq33(3,:) = [];   % remove third row
phi_neq33(:,3) = [];   % remove third column

phi_3neq3 = Phi;
phi_3neq3(:,3) = [];
phi_3neq3 = phi_3neq3(3,:);

% (d \xi_t/ d \xi_0) eq. 16
dxi = phi_neq33 - (1/vz)*[vx; vy; ax; ay; az]*phi_3neq3;


if ~isempty(Cj_target)
    % dC_j /d \xi 
    dCj = Jacobi_xi_derivative(X0);

    % (dK / d \xi_0)_6x5
    dK = [dxi - speye(5,5); dCj];

elseif isempty(Cj_target)
    dK = (dxi - speye(5,5));
end


% Compute singular value decomposition of dK
[U, D, V] = svd(dK);

% Construct diagonal matrix S as in R&L
Smat = zeros(size(dK'));
for i = 1:min(size(D))
    if D(i,i) > epsilon
        Smat(i,i) = 1/D(i,i);
    else
        Smat(i,i) = 0;
    end
end

% Pseudoinverse of the Jacobian
dK_plus = V * Smat * U';

% Correction to the initial conditions
delta_xi0 = -dK_plus * K;

%% Stability indices (all of them)
[~,D] = eigs(Phi);

 D = diag(D);

 for i = 1:6
     stab_long(i) = .5*(D(i) + 1/D(i));
 end
 
 [~, idx] = sort(stab_long);
 stab_long = stab_long(idx);
 stab = [stab_long(1), stab_long(3), stab_long(5)];

 
 %% Alpha and Beta indices
 alpha = 2 - trace(Phi);
 beta = .5 * (alpha^2 + 2 - trace(Phi^2));
 alpha_beta = [alpha, beta];
 
%% Derivative of the Jacobi constant 
    function dCj = Jacobi_xi_derivative(X0)

        f0 = CR3BP_eom_Moon(0,X0);

        vx0 = f0(1); vy0 = f0(2); vz0 = f0(3);
        ax0 = f0(4); ay0 = f0(5);

        % Recover potential derivatives from the equations of motions
        Ux = ax0 - 2*vy0;
        Uy = ay0 + 2*vx0;
              
        dCj =  [2*Ux, 2*Uy, -2*vx0, -2*vy0, -2*vz0];
   
    end

end
