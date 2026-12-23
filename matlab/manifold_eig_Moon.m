%% Compute monodromy egenvectors for manifolds
% takes as inputs the full period T, and initial condition X0
% phi_T is the Monodromy matrix, i.e. STM(T, X0)

function [v_s,v_u, D, phi_T] = manifold_eig_Moon(T, X0)

% Compute Monodromy matrix, Moon centered
[~, phi_T] = STM_Moon(T, X0);

%% Eigenvectors
[V_full,D] = eigs(phi_T);

 D = diag(D);

% Remove eigenvalues close to 1
threshold = 1e-2;
is_near_one = abs(D - 1) < threshold;
D = D(~is_near_one);
V = V_full(:, ~is_near_one);

% Remove eigenvalues with large imaginary part
is_small_imag = abs(imag(D)) < threshold;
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
