%% Performs the differential correction of the orbit given X0, tf and the strategy
function [delta_x0, delta_z0, delta_vy0, delta_vz0, stab, alpha_beta] = diff_corrector(tf, X0, fix_xz)

[Xtf, phi] = STM(tf, X0);

f = CR3BP_eom(0,Xtf); 
vx = f(1); vy = f(2); vz = f(3);
ax = f(4); ay = f(5); az = f(6);
xf = Xtf(1); yf = Xtf(2); zf = Xtf(3);

delta_x0 = 0; delta_z0 = 0;
delta_vy0 = 0;delta_vz0 = 0;

stab = [0 0 0]; alpha_beta = [0 0];

%% Symmetry w.r.t. xz plane
% See "Howell - 3D halo orbits"
%% Case x0 fixed
if fix_xz == 1
    M = [phi(4,3) phi(4,5); phi(6,3) phi(6,5)] - (1/vy)*[ax; az]*[phi(2,3) phi(2,5)];
    b = [-vx; -vz];
    delta = M\b;
    delta_z0 = delta(1); delta_vy0 = delta(2);
end

%% Case z0 fixed
if fix_xz == 2
    M = [phi(4,1) phi(4,5); phi(6,1) phi(6,5)] - (1/vy)*[ax; az]*[phi(2,1) phi(2,5)];
    b = [-vx; -vz];
    delta = M\b;
    delta_x0 = delta(1); delta_vy0 = delta(2);
    
end

%% Symmetry w.r.t. x axis
% Grebow page 50
if fix_xz == 3 || fix_xz == 4

    if fix_xz == 3
        yf = 0;
    elseif fix_xz == 4
        zf = 0;
    end

    M =[phi(2,1) phi(2,6) vy;
        phi(3,1) phi(3,6) vz;
        phi(4,1) phi(4,6) ax];
    
    b = [-yf; -zf; -vx];
    delta = M\b;
    delta_x0 = delta(1); delta_vz0 = delta(2);  

end

if fix_xz == 5 || fix_xz == 6

    if fix_xz == 5
        yf = 0;
    elseif fix_xz == 6
        zf = 0;
    end

    M =[phi(2,1) phi(2,5) vy;
        phi(3,1) phi(3,5) vz;
        phi(4,1) phi(4,5) ax];
    
    b = [-yf; -zf; -vx];
    delta = M\b;
    delta_x0 = delta(1); delta_vy0 = delta(2);

end

%% Symmetry w.r.t. to both xz and xy plane
% Grebow page 50
if fix_xz == 7 

    M =[phi(2,1) phi(2,6) vy;
        phi(4,1) phi(4,6) ax;
        phi(6,1) phi(6,6) az];
    
    b = [0; -vx; -vz];
    delta = M\b;
    delta_x0 = delta(1); delta_vz0 = delta(2);  

end


%% Find monodromy matrix from STM(T/2) - see Breakwell, Brown (1979) Eq. 2.6 - 2.7 and compute stability indices, alpha/beta
% at the moment this part only works with DRO, Lyapunov and Halo families,
% for the other families the full monodromy matrix needs to be computed

% % for strategy 7 only it is tf = T/4 hence T/2 = 2*tf
% if fix_xz == 7
%     [~, phi] = STM(2*tf, X0);
% end

if fix_xz <= 2

I3= eye(3); 
Zero = 0*I3;
K = [0 2 0; -2 0 0; 0 0 0];

A_mat = eye(6);
A_mat(2,2) = -1; A_mat(4,4) = -1; A_mat(6,6) = -1;

Bcell = {Zero, I3; -I3, K};
B_mat = cell2mat(Bcell);

Ccell = {K, -I3; I3, Zero};
C_mat = cell2mat(Ccell);

phi_var =  A_mat * B_mat * phi' * C_mat * A_mat;
phi_T = phi_var * phi;

%% Stability indices (all of them)
[~,D] = eigs(phi_T);

 D = diag(D);

 for i = 1:6
     stab_long(i) = .5*(D(i) + 1/D(i));
 end
 
 [~, idx] = sort(stab_long);

 stab_long = stab_long(idx);

 stab = [stab_long(1), stab_long(3), stab_long(5)];

 %% Alpha and Beta indices
 alpha = 2 - trace(phi_T);
 beta = .5 * (alpha^2 + 2 - trace(phi_T^2));
 alpha_beta = [alpha, beta];

end

end


% The following are called externally
