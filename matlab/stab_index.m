%% Compute stability indices and alpha/beta for Broucke diagram
% takes as inputs the full period T, X0, and full

function [stab, alpha_beta] = stab_index(T, X0, full)


%% Full period of half?
% 1: use full Monodromy matrix
% 0: recover Monodromy matrix from STM at T/2 (for some reason atm works only for Lyapunov, DRO, Halo

if full == 0
    [~, phi] = STM(T/2, X0);
elseif full == 1
    [~, phi_T] = STM(T, X0);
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

%% Stability indices (all of them)
[~,D] = eigs(phi_T);

 D = diag(D);

 for i = 1:6
     stab_long(i) = .5*(D(i) + 1/D(i));
 end
 
 [~, idx] = sort(stab_long);

 stab_long = stab_long(idx);

 stab = [stab_long(1), stab_long(3), stab_long(5)];


% reduced 4x4 as in Breakwell, Brown


%% Alpha and Beta indices 
alpha = 2 - trace(phi_T);
beta = .5 * (alpha^2 + 2 - trace(phi_T^2));
alpha_beta = [alpha, beta];


end


%The following are called externally
