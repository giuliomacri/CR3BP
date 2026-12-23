%% Compute monodromy egenvectors for manifolds
% takes as inputs the full period T, and initial condition X0
% phi_T is the Monodromy matrix, i.e. STM(T, X0)

function [v_s, v_u, D, phi_T] = manifold_eig(T, X0, full)


%% Full period of half?
% 1: use full Monodromy matrix
% 0: recover Monodromy matrix from STM at T/2 (for some reason atm works only for Lyapunov, DRO, Halo)

if nargin <= 2 
    full = 1;
end

if  full == 1
    [~, phi_T] = STM(T, X0);
elseif full == 0
    [~, phi] = STM(T/2, X0);
end


if full == 0
    %% Find monodromy matrix from STM(T/2)  - see Breakwell, Brown (1979)
    % Eq. 2.6 - 2.7

    I3= eye(3);
    Zero = 0*I3;
    K = [0 2 0; -2 0 0; 0 0 0];

    A_mat = eye(6);
    A_mat(2,2) = -1; A_mat(4,4) = -1; A_mat(6,6) = -1;

    Bcell = {Zero, I3; -I3, K};
    B_mat = cell2mat(Bcell);

    Ccell = {K, -I3; I3, Zero};
    C_mat = cell2mat(Ccell);

    phi_var =  A_mat * B_mat * phi' * C_mat * A_mat ;
    phi_T = phi_var * phi; %Monodromy matrix

end


%% Eigenvectors
[V_full,D_full] = eigs(phi_T);

 D = diag(D_full);

% Remove eigenvalues close to 1
eig_threshold = 1e-3;
is_near_one = abs(D - 1) < eig_threshold;
D = D(~is_near_one);
V = V_full(:, ~is_near_one);

% Remove eigenvalues with large imaginary part
is_small_imag = abs(imag(D)) < eig_threshold;
D = D(is_small_imag);
V = V(:, is_small_imag);

% Sort the remaining eigenvalues
[~, indices] = sort(abs(real(D)));
D = D(indices);
V = V(:, indices);

if length(D) >= 2
    v_s = V(:,1)';   % stable
    v_u = V(:,end)'; % unstable

    % second stable/unstable pair
    if length(D) == 4    
        v_s(2,:) = V(:,2)';     
        v_u(2,:) = V(:,end-1)'; 
    end
else
    v_s = zeros(1,6); v_u = v_s;
    
end


end


% Old stuff
