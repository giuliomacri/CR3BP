%% Invariant manifolds of Lyapunov orbits, Poicaré cuts and Homoclinic/Heteroclinic connections


close all
clear all

global mu options

load_config;
data_folder = config.folder;
mu = config.mu;

% Initialize tolerances
ode_tol = 1e-13;
tstep = 1e-3; %initial time step for myRK4 inside Poincare_finder.m
tol_cross = 1e-10; % tolerance of plane crossing inside Poincare_finder.m, (avoid lower tolerances for speed)

options=odeset('RelTol',ode_tol,'AbsTol', ode_tol, 'MaxStep', 2e2);

%% Number of trajectories
N = 50; %higher is better!

%% Choose L1 or L2 Lyapunov Homoclinic or Heteroclinic from Li to Lj ([i, j]), i,j = 1,2
% this script can only compute (1,2)-Homoclinic, or (1,1)/(2,2)-Heteroclinic
% Choose among: L_vec = 1, 2, [1 2], [2 1]
L_vec = [1 2];

%% Choose (p,q):
% pq = 1, for (1-1)-Heteroclinic,
% pq = 2, for (1,2)-Homoclinic and (2,2)-Heteroclinic
pq = 1;

%% Compute Heteroclinic/Homoclinic connection if it exists (1), or only invariant manifolds (0)
% Choose: connection = 0 if you want manifolds only
connection = 1;

% Interior or Exterior connection?
moon_int_ext = 1;

%% Choose Lagrangian point: L1, L2, L3
%L = 1 for L1, L = 2 for L2

for L = L_vec
    
    if L == 1
        load(fullfile(data_folder, "Lyapunov_family_L1.mat")); 
       
    elseif L == 2
        load(fullfile(data_folder, "Lyapunov_family_L2.mat")); 
      
    end
    

    %% Choose orbit based on Jacobi constant or use default values
    % For Heteroclinic: above C = 3.169125 no intersection but extremely close, C = 3.15975 still 2 intersections, below gets stuck
    % For Homoclinic L1: C = 3.182
    % For Homoclinic L2: C = 3.165
    Cj = 3.15; default = 1;

    if default == 1
        %(1-1)-heteroclinic
        if length(L_vec) == 2 && pq == 1
            Cj = 3.15;
            %(2-2)-heteroclinic
        elseif length(L_vec) == 2 && pq == 2
            Cj = 3.16;
            %(1-2)-homoclinic L1
        elseif length(L_vec) == 1 && L_vec(1) == 1
            Cj = 3.182; pq = 2;
            %(1-2)-homoclinic L2
        elseif length(L_vec) == 1 && L_vec(1) == 2
            Cj = 3.165;  pq = 2;
        end
            % homoclinic L2 in the exterior region
        if moon_int_ext == 2 && L == 2
            pq = 1; Cj = 3.1;
            % % homoclinic L1 in the interior region
        elseif moon_int_ext == 2 && L == 1
            pq = 1; Cj = 3.12; 
        end
    end


    % Compute L1 and L2 Lyapunov orbits with the same Jacobi constant
    if length(L_vec) == 2
        [X0, T, Cj_true] = Jacobi_DC_Lyapunov(Cj, L);
    elseif length(L_vec) == 1
        [index_Cj] = Jacobi_closest_finder(Cj, L, "Lyapunov");
        Cj_true(L) = Lyapunov_Jacobi(index_Cj,:);
        X0 = Lyapunov_family(index_Cj,:);
        T = Lyapunov_period(index_Cj);
    end

    tspan_lin = linspace(0,T,5e3);
    [t_Li,X_Li]=ode89(@CR3BP_eom,tspan_lin,X0,options);

    if L == 1
        t_L1 = t_Li; X_L1 = X_Li;
    elseif L == 2
        t_L2 = t_Li; X_L2 = X_Li;
    end

    [vs,vu,D] = manifold_eig(T, X0);

    if length(D) == 2
        fprintf('P.O. has 1 unstable/stable pair of eigenvalues: D = %.2f, 1/D = %.2g  \n', D(2), D(1));
    elseif length(D) == 4
        fprintf('P.O. has 2 unstable/stable pairs of eigenvalues: D1 = %.2f, 1/D1 = %.2g D2 = %.2f, 1/D2 = %.2f \n', D(4), D(1), D(3), D(2));
    end

    % Initialize Poincaré sections, for 1st and 2nd crossing
    PC1s = zeros(N,6); PC2s = zeros(N,6);
    PC1u = zeros(N,6); PC2u = zeros(N,6);

    %% Plot manifolds
    figure(1)
    hold on

    %Time span integration for the manifold
    if moon_int_ext == 1
        tspanifold = [0 3*T];
    elseif moon_int_ext == 2 && L == 2
        tspanifold = [0 5*T];
    elseif moon_int_ext == 2 && L == 1
        tspanifold = [0 3.2*T];
    end
    tspanifold_bw = -tspanifold;

    %% Main cycle
    nti = 1;
    for ti = 1 : floor(length(t_Li)/N) : length(t_Li)

        [vs,vu,D] = manifold_eig(T, X_Li(ti,:));

        % if there are 2 stable and 2 unstable eigenvectors pick those corresponding to the largest D / smallest 1/D
        if length(D) == 4
            vs = vs(1,:); vu = vu(1,:);
        end

        eps = 1e-6; % as in Topputo (2015)

        % Compute stable branches
        X0_s1 = X_Li(ti,:) + eps * vs;
        X0_s2 = X_Li(ti,:) - eps * vs;
        [t_s1,X_s1]=ode89(@CR3BP_eom,tspanifold_bw,X0_s1,options);
        [t_s2,X_s2]=ode89(@CR3BP_eom,tspanifold_bw,X0_s2,options);

        % Compute unstable branches
        X0_u1 = X_Li(ti,:) + eps * vu;
        X0_u2 = X_Li(ti,:) - eps * vu;
        [t_u1,X_u1]=ode89(@CR3BP_eom,tspanifold,X0_u1,options);
        [t_u2,X_u2]=ode89(@CR3BP_eom,tspanifold,X0_u2,options);

        %% First approximation of Poincaré cuts

        % Poincaré plane: ax + by + cz = d given as plane_id = [a, b, c, d]
        % Moon plane: x = 1-mu,
        % Earth plane: x = -mu
        moon_plane_id = [1, 0, 0, 1-mu];
        earth_plane_id = [1, 0, 0, -mu];

        if moon_int_ext == 1
            n_cut = pq; %number of intersection we need for moon plane

            is1 = Poincare_counter(moon_plane_id, n_cut, X_s1);
            is2 = Poincare_counter(moon_plane_id, n_cut, X_s2);
            iu1 = Poincare_counter(moon_plane_id, n_cut, X_u1);
            iu2 = Poincare_counter(moon_plane_id, n_cut, X_u2);

            % 1st Poicaré cut at Earth plane: x = -mu
            ies1 =  Poincare_counter(earth_plane_id, 1, X_s1);
            ies2 =  Poincare_counter(earth_plane_id, 1, X_s2);
            ieu1 =  Poincare_counter(earth_plane_id, 1, X_u1);
            ieu2 =  Poincare_counter(earth_plane_id, 1, X_u2);
        elseif moon_int_ext == 2 && L == 1

            
            nc = 1; 
            moon_plane_id = [1, 0, 0, .98]; %sketchy
            % 1st Poicaré cut at Moon plane
            is1 = Poincare_counter(moon_plane_id, nc, X_s1);
            is2 = Poincare_counter(moon_plane_id, nc, X_s2);
            iu1 = Poincare_counter(moon_plane_id, nc, X_u1);
            iu2 = Poincare_counter(moon_plane_id, nc, X_u2);

            % 1st Poicaré cut at Earth plane: x = -mu
            is1_05 =  Poincare_counter(earth_plane_id, 1, X_s1);
            is2_05 =  Poincare_counter(earth_plane_id, 1, X_s2);
            iu1_05 =  Poincare_counter(earth_plane_id, 1, X_u1);
            iu2_05 =  Poincare_counter(earth_plane_id, 1, X_u2);

            
            % Now we can look for crossing with y = 0;
            xz_plane = [0, 1, 0, 0];
            ies1 =  Poincare_counter(xz_plane, 1, X_s1(is1_05:end,:)); ies1 = ies1 + is1_05-1;
            ies2 =  Poincare_counter(xz_plane, 1, X_s2(is2_05:end,:)); ies2 = ies2 + is2_05-1;
            ieu1 =  Poincare_counter(xz_plane, 1, X_u1(iu1_05:end,:)); ieu1 = ieu1 + iu1_05-1;
            ieu2 =  Poincare_counter(xz_plane, 1, X_u2(iu2_05:end,:)); ieu2 = ieu2 + iu2_05-1;

        elseif moon_int_ext == 2 && L == 2
            nc = 1;
            % 1st Poicaré cut at Moon plane
            is1 = Poincare_counter(moon_plane_id, nc, X_s1);
            is2 = Poincare_counter(moon_plane_id, nc, X_s2);
            iu1 = Poincare_counter(moon_plane_id, nc, X_u1);
            iu2 = Poincare_counter(moon_plane_id, nc, X_u2);

            % 1st Poicaré cut at plane: y = yb 
            ybb = 0.5;
            y05p_plane = [0, 1, 0,  ybb];
            y05m_plane = [0, 1, 0, -ybb];

            is1_05 =  Poincare_counter(y05p_plane, nc, X_s1);
            is2_05 =  Poincare_counter(y05p_plane, nc, X_s2);
            iu1_05 =  Poincare_counter(y05m_plane, nc, X_u1);
            iu2_05 =  Poincare_counter(y05m_plane, nc, X_u2);

            % Now we can look for crossing with y = 0;
            xz_plane = [0, 1, 0, 0];
            ies1 =  Poincare_counter(xz_plane, 1, X_s1(is1_05:end,:)); ies1 = ies1 + is1_05-1;
            ies2 =  Poincare_counter(xz_plane, 1, X_s2(is2_05:end,:)); ies2 = ies2 + is2_05-1;
            ieu1 =  Poincare_counter(xz_plane, 1, X_u1(iu1_05:end,:)); ieu1 = ieu1 + iu1_05-1;
            ieu2 =  Poincare_counter(xz_plane, 1, X_u2(iu2_05:end,:)); ieu2 = ieu2 + iu2_05-1;
        end

        %% Now we refine the 1st and 2nd crossing with the moon plane!
        bs = 10; % backward step in index as safety measure
        yb = .2; % restrict to crossings in the interior region

        if moon_int_ext == 1
            if length(is1) >= pq && abs(X_s1(is1(1),2)) < yb
                for j = 1 : length(is1)
                    [tf_vec_s1(j), Xtf_vec_s1(j,:)] = Poincare_finder(X_s1(is1(j)-bs,:), moon_plane_id, tspanifold_bw, tstep, tol_cross);
                end
            end
            if length(is2) >= pq && abs(X_s2(is2(1),2)) < yb
                for j = 1 : length(is2)
                    [tf_vec_s2(j), Xtf_vec_s2(j,:)] = Poincare_finder(X_s2(is2(j)-bs,:), moon_plane_id, tspanifold_bw, tstep, tol_cross);
                end
            end
            if length(iu1) >= pq && abs(X_u1(iu1(1),2)) < yb
                for j = 1 : length(iu1)
                    [tf_vec_u1(j), Xtf_vec_u1(j,:)] = Poincare_finder(X_u1(iu1(j)-bs,:), moon_plane_id, tspanifold, tstep, tol_cross);
                end
            end
            if length(iu2) >= pq && abs(X_u2(iu2(1),2)) < yb
                for j = 1 : length(iu2)
                    [tf_vec_u2(j), Xtf_vec_u2(j,:)] = Poincare_finder(X_u2(iu2(j)-bs,:), moon_plane_id, tspanifold, tstep, tol_cross);
                end
            end

            
        elseif moon_int_ext == 2 && L == 1
            pq = 1; yb = 1;
            if length(ies1) >= pq && abs(X_s1(ies1(1),2)) < yb && isempty(is1)
                for j = 1% : length(ies1)
                    [tf_vec_s1(j), Xtf_vec_s1(j,:)] = Poincare_finder(X_s1(ies1(j)-bs,:), xz_plane, tspanifold_bw, tstep, tol_cross);
                end
            end
            if length(ies2) >= pq && abs(X_s2(ies2(1),2)) < yb && isempty(is2)
                for j = 1% : length(ies2)
                    [tf_vec_s2(j), Xtf_vec_s2(j,:)] = Poincare_finder(X_s2(ies2(j)-bs,:), xz_plane, tspanifold_bw, tstep, tol_cross);
                end
            end
            if length(ieu1) >= pq && abs(X_u1(ieu1(1),2)) < yb && isempty(iu1)
                for j = 1% : length(ieu1)
                    [tf_vec_u1(j), Xtf_vec_u1(j,:)] = Poincare_finder(X_u1(ieu1(j)-bs,:), xz_plane, tspanifold, tstep, tol_cross);
                end
            end
            if length(ieu2) >= pq && abs(X_u2(ieu2(1),2)) < yb && isempty(iu2)
                for j = 1% : length(ieu2)
                    [tf_vec_u2(j), Xtf_vec_u2(j,:)] = Poincare_finder(X_u2(ieu2(j)-bs,:), xz_plane, tspanifold, tstep, tol_cross);
                end
            end
            

        elseif moon_int_ext == 2 && L == 2

            if length(is1) >= 1
                [tf_vec_s1(1), Xtf_vec_s1(1,:)] = Poincare_finder(X_s1(is1(1)-bs,:), xz_plane, tspanifold_bw, tstep, tol_cross);

            end
            if length(is2) >= 1
                [tf_vec_s2(1), Xtf_vec_s2(1,:)] = Poincare_finder(X_s2(is2(1)-bs,:), xz_plane, tspanifold_bw, tstep, tol_cross);

            end
            if length(iu1) >= 1
                [tf_vec_u1(1), Xtf_vec_u1(1,:)] = Poincare_finder(X_u1(iu1(1)-bs,:), xz_plane, tspanifold, tstep, tol_cross);

            end
            if length(iu2) >= 1
                [tf_vec_u2(1), Xtf_vec_u2(1,:)] = Poincare_finder(X_u2(iu2(1)-bs,:), xz_plane, tspanifold, tstep, tol_cross);

            end
        end

        fprintf('Manifold trajectory number %d computed \n', nti)

        %% Save the dynamical state at the 1st and 2nd Poincaré cut
        if moon_int_ext == 1
            if length(is1) >= pq && abs(X_s1(is1(1),2)) < yb
                PC1s(nti,:) = Xtf_vec_s1(1,:);
                if pq >= 2
                    PC2s(nti,:) = Xtf_vec_s1(2,:);
                end
            elseif length(is2) >= pq && abs(X_s2(is2(1),2)) < yb
                PC1s(nti,:) = Xtf_vec_s2(1,:);
                if pq >= 2
                    PC2s(nti,:) = Xtf_vec_s2(2,:);
                end
            end
            if length(iu1) >= pq && abs(X_u1(iu1(1),2)) < yb
                PC1u(nti,:) = Xtf_vec_u1(1,:);
                if pq >= 2
                    PC2u(nti,:) = Xtf_vec_u1(2,:);
                end
            elseif length(iu2) >= pq && abs(X_u2(iu2(1),2)) < yb
                PC1u(nti,:) = Xtf_vec_u2(1,:);
                if pq >= 2
                    PC2u(nti,:) = Xtf_vec_u2(2,:);
                end
            end
        elseif moon_int_ext == 2
            if L == 1
                    %% Save the dynamical state at the 1st and 2nd Poincaré cut
                if length(ies1) >= 1     %&& (Xtf_vec_s1(1,1) > -1 &&  Xtf_vec_s1(1,1) < -.1)
                    PC1s(nti,:) = Xtf_vec_s1(1,:);
                 
                elseif length(ies2) >= 1 %&& (Xtf_vec_s2(1,1) > -1 &&  Xtf_vec_s2(1,1) < -.1)
                    PC1s(nti,:) = Xtf_vec_s2(1,:);
                
                end
                if length(ieu1) >= 1     %&& (Xtf_vec_u1(1,1) > -1 &&  Xtf_vec_u1(1,1) < -.1)
                    PC1u(nti,:) = Xtf_vec_u1(1,:);
                    %PC2u(nti,:) = Xtf_vec_u1(2,:);
                elseif length(ieu2) >= 1 %&& (Xtf_vec_u2(1,1) > -1 &&  Xtf_vec_u2(1,1) < -.1)
                    PC1u(nti,:) = Xtf_vec_u2(1,:);
                    %PC2u(nti,:) = Xtf_vec_u2(2,:);
                end

            elseif L == 2
                    %% Save the dynamical state at the 1st and 2nd Poincaré cut
                if length(is1) >= 1 && Xtf_vec_s1(1,1) < -1
                    PC1s(nti,:) = Xtf_vec_s1(1,:);
                    %PC2s(nti,:) = Xtf_vec_s1(2,:);
                elseif length(is2) >= 1 && Xtf_vec_s2(1,1) < -1
                    PC1s(nti,:) = Xtf_vec_s2(1,:);
                    %PC2s(nti,:) = Xtf_vec_s2(2,:);
                end
                if length(iu1) >= 1 && Xtf_vec_u1(1,1) < -1
                    PC1u(nti,:) = Xtf_vec_u1(1,:);
                    %PC2u(nti,:) = Xtf_vec_u1(2,:);
                elseif length(iu2) >= 1 && Xtf_vec_u2(1,1) < -1
                    PC1u(nti,:) = Xtf_vec_u2(1,:);
                    %PC2u(nti,:) = Xtf_vec_u2(2,:);
                end
            end
        end

        %% Cut at Earth and Moon planes
        if moon_int_ext == 1
            if L == 1
                % Moon plane cut
                if ~isempty(is1); X_s1 = X_s1(1:is1(1),:); end
                if ~isempty(is2); X_s2 = X_s2(1:is2(1),:); end
                if ~isempty(iu1); X_u1 = X_u1(1:iu1(1),:); end
                if ~isempty(iu2); X_u2 = X_u2(1:iu2(1),:); end

                %Earth plane cut
                if ~isempty(ies1) && isempty(is1); X_s1 = X_s1(1:ies1(1),:); end
                if ~isempty(ies2) && isempty(is2); X_s2 = X_s2(1:ies2(1),:); end
                if ~isempty(ieu1) && isempty(iu1); X_u1 = X_u1(1:ieu1(1),:); end
                if ~isempty(ieu2) && isempty(iu2); X_u2 = X_u2(1:ieu2(1),:); end

            elseif L == 2

                % Moon plane cut
                if ~isempty(is1); X_s1 = X_s1(1:is1(1),:); end
                if ~isempty(is2); X_s2 = X_s2(1:is2(1),:); end
                if ~isempty(iu1); X_u1 = X_u1(1:iu1(1),:); end
                if ~isempty(iu2); X_u2 = X_u2(1:iu2(1),:); end
            end

 

        elseif moon_int_ext == 2 
           
            if L == 1                        
                
                
                
                % y = 0 plane cut
                if ~isempty(ies1); X_s1 = X_s1(1:ies1(1),:); end
                if ~isempty(ies2); X_s2 = X_s2(1:ies2(1),:); end
                if ~isempty(ieu1); X_u1 = X_u1(1:ieu1(1),:); end
                if ~isempty(ieu2); X_u2 = X_u2(1:ieu2(1),:); end    

                
                if ~isempty(is1); X_s1 = X_s1(1:is1(1),:); end
                if ~isempty(is2); X_s2 = X_s2(1:is2(1),:); end
                if ~isempty(iu1); X_u1 = X_u1(1:iu1(1),:); end
                if ~isempty(iu2); X_u2 = X_u2(1:iu2(1),:); end
                

              
            elseif L == 2
                % y = 0 plane cut
                if ~isempty(ies1); X_s1 = X_s1(1:ies1(1),:); end
                if ~isempty(ies2); X_s2 = X_s2(1:ies2(1),:); end
                if ~isempty(ieu1); X_u1 = X_u1(1:ieu1(1),:); end
                if ~isempty(ieu2); X_u2 = X_u2(1:ieu2(1),:); end
    
                % Moon plane cut
                if ~isempty(is1) && abs(X_s1(is1(1),2)) < yb; X_s1 = X_s1(1:is1(1),:); end
                if ~isempty(is2) && abs(X_s2(is2(1),2)) < yb; X_s2 = X_s2(1:is2(1),:); end
                if ~isempty(iu1) && abs(X_u1(iu1(1),2)) < yb; X_u1 = X_u1(1:iu1(1),:); end
                if ~isempty(iu2) && abs(X_u2(iu2(1),2)) < yb; X_u2 = X_u2(1:iu2(1),:); end
            end
        end


        %% Plot manifold trajectories (only N_plot of them)
        N_plot = min(50,N); % how many to plot

        if moon_int_ext == 2 
            skip = 10;
        else
            skip = 1;
        end
        X_s1_plot = X_s1([1: skip : end, end], :);
        X_s2_plot = X_s2([1: skip : end, end], :);
        X_u1_plot = X_u1([1: skip : end, end], :);
        X_u2_plot = X_u2([1: skip : end, end], :);

        if mod(nti, floor(N/N_plot)) == 0
            stab1 = plot3(X_s1_plot(:,1),X_s1_plot(:,2),X_s1_plot(:,3),'-','color','r'); hold on
            stab2 = plot3(X_s2_plot(:,1),X_s2_plot(:,2),X_s2_plot(:,3),'-','color','r');
            unstab1 = plot3(X_u1_plot(:,1),X_u1_plot(:,2),X_u1_plot(:,3),'-','color','b');
            unstab2 = plot3(X_u2_plot(:,1),X_u2_plot(:,2),X_u2_plot(:,3),'-','color','b');
        end

        nti = nti +1;
    end


    %% Plot Poincare cut at Moon plane in y, vy
    if connection == 1 && moon_int_ext == 1

        figure(2)
        hold on

        if pq == 1 && L == 1
            if  L_vec(1) == 1
                rows_to_remove = PC1u(:, 2) > 0; PC1u(rows_to_remove, :) = [];
            elseif  L_vec(2) == 1
                rows_to_remove = PC1s(:, 2) < 0; PC1s(rows_to_remove, :) = [];
            end
        end

        rows_to_remove = abs(PC1u(:, 2)) > yb; PC1u(rows_to_remove, :) = [];
        rows_to_remove = abs(PC1s(:, 2)) > yb; PC1s(rows_to_remove, :) = [];

        if pq >= 2
            rows_to_remove = abs(PC2u(:, 2)) > yb; PC2u(rows_to_remove, :) = [];
            rows_to_remove = abs(PC2s(:, 2)) > yb; PC2s(rows_to_remove, :) = [];
        end

        % Join endpoints of the curve
        PC1u(end+1,:) = PC1u(1,:);
        PC1s(end+1,:) = PC1s(1,:);
        if pq >= 2
            PC2u(end+1,:) = PC2u(1,:);
            PC2s(end+1,:) = PC2s(1,:);
        end

        lw = 2;
        if length(L_vec) == 2
            if L == 1

                if L == L_vec(1)
                    unstab_cross1 = plot(PC1u(:,2),PC1u(:,5),'-','color','b',LineWidth=lw); %1st crossing
                    y1u = PC1u(:,2); vy1u = PC1u(:,5);
                else
                    stab_cross1 = plot(PC1s(:,2),PC1s(:,5),'-','color','r',LineWidth=lw);
                    y1s = PC1s(:,2); vy1s = PC1s(:,5);
                end

                if pq >= 2

                    if L == L_vec(1)
                        unstab_cross2 = plot(PC2u(:,2),PC2u(:,5),'-','color','b',LineWidth=lw); %2nd crossing
                        y2u = PC2u(:,2); vy2u = PC2u(:,5);
                    else

                        stab_cross2 = plot(PC2s(:,2),PC2s(:,5),'-','color','r',LineWidth=lw);
                        y2s = PC2s(:,2); vy2s = PC2s(:,5);
                    end
                end

            elseif L == 2


                if L == L_vec(2)
                    stab_cross1 = plot(PC1s(:,2),PC1s(:,5),'-','color','r',LineWidth=lw);
                    y1s = PC1s(:,2); vy1s = PC1s(:,5);
                else
                    unstab_cross1 = plot(PC1u(:,2),PC1u(:,5),'-','color','b',LineWidth=lw); %1st crossing
                    y1u = PC1u(:,2); vy1u = PC1u(:,5);
                end

                if pq >= 2
                    if L == L_vec(2)
                        stab_cross2 = plot(PC2s(:,2),PC2s(:,5),'-','color','r',LineWidth=lw);
                        y2s = PC2s(:,2); vy2s = PC2s(:,5);
                    else
                        unstab_cross2 = plot(PC2u(:,2),PC2u(:,5),'-','color','b',LineWidth=lw); %2nd crossing
                        y2u = PC2u(:,2); vy2u = PC2u(:,5);
                    end
                end
            end

        elseif length(L_vec) == 1

            %solid
            unstab_cross1 = plot(PC1u(:,2),PC1u(:,5),'-','color','b',LineWidth=lw); %1st crossing
            stab_cross2 = plot(PC2s(:,2),PC2s(:,5),'-','color','r',LineWidth=lw);

            %dashed
            %unstab_cross2 = plot(PC2u(:,2),PC2u(:,5),':','color','b',LineWidth=lw); %2nd crossing
            %stab_cross1 = plot(PC1s(:,2),PC1s(:,5),':','color','r',LineWidth=lw);

            y1u = PC1u(:,2); vy1u = PC1u(:,5);
            y1s = PC1s(:,2); vy1s = PC1s(:,5);

            y2u = PC2u(:,2); vy2u = PC2u(:,5);
            y2s = PC2s(:,2); vy2s = PC2s(:,5);

        end

        xlabel('$y$','interpreter', 'latex');
        ylabel('$\dot{y}$','interpreter', 'latex');

    elseif connection == 1 && moon_int_ext == 2

        figure(2)
        hold on
    
        if L ==  2
    
            %Remove bad points
            xbtol = -1; vxbtol = 3;
            rows_to_remove = PC1u(:, 1) > xbtol; PC1u(rows_to_remove, :) = [];
            rows_to_remove = PC1s(:, 1) > xbtol; PC1s(rows_to_remove, :) = [];
    
            rows_to_remove = abs(PC1u(:, 4)) > vxbtol ; PC1u(rows_to_remove, :) = [];
            rows_to_remove = abs(PC1s(:, 4)) > vxbtol ; PC1s(rows_to_remove, :) = [];

        elseif L == 1
            
            %xbtol =  -.1;
            %Remove bad points
            %rows_to_remove = PC1u(:, 1) > xbtol; PC1u(rows_to_remove, :) = [];
            %rows_to_remove = PC1s(:, 1) > xbtol; PC1s(rows_to_remove, :) = [];
    
        end

        % Join endpoints of the curve
        PC1u(end+1,:) = PC1u(1,:);
        PC1s(end+1,:) = PC1s(1,:);
    
 
        lw = 2;
        if L == 1
            unstab_cross1 = plot(PC1u(:,1),PC1u(:,4),'-','color','b',LineWidth=lw); %1st crossing

            % care we are artificially constructing PC1s for symmetry!
            PC1s(:,1) =   PC1u(:,1);
            PC1s(:,4) = - PC1u(:,4);
            stab_cross1 = plot(PC1s(:,1),PC1s(:,4),'-','color','r',LineWidth=lw); %numerical
            
            y1u = PC1u(:,1); vy1u = PC1u(:,4);
            y1s = PC1s(:,1); vy1s = PC1s(:,4);
        elseif L == 2
            unstab_cross1 = plot(PC1u(:,1),PC1u(:,4),'-','color','b',LineWidth=lw); %1st crossing
            stab_cross1 = plot(PC1s(:,1),PC1s(:,4),'-','color','r',LineWidth=lw);
            %stab_cross2 = plot(PC2s(:,2),PC2s(:,5),'-','color','r',LineWidth=lw);
    
            y1u = PC1u(:,1); vy1u = PC1u(:,4);
            y1s = PC1s(:,1); vy1s = PC1s(:,4);
        end
    
        xlabel('$x$','interpreter', 'latex');
        ylabel('$\dot{x}$','interpreter', 'latex');


    end

end


% Initialize orbits figure
figure(1)
hold on

sz = 3;
% Plot moon line
if moon_int_ext == 1
    xline(1-mu,'LineWidth', sz)
elseif moon_int_ext == 2 && L == 2
    % Exterior line
    x = linspace(-4.03, -1.72, 2);
    plot(x, 0*x + 0, 'Color', [.5,.5,.5]', 'LineWidth', sz) 

elseif moon_int_ext == 2 && L == 1
    % Interior line
    x = linspace(-0.82, -0.26, 2);
    plot(x, 0*x + 0, 'Color', [.5,.5,.5]', 'LineWidth', sz) 

    
end


% Plot Lyapunov orbit
orbit = plot3(X_Li(:,1),X_Li(:,2),X_Li(:,3),'-','color','k','LineWidth', sz);

% Plot ZVC
ZVC_plot(X0);

% Plot Lagrangian Points
lagrangian_plotter(mu,0)

% Adjust aspect ratio (4:3)
if length(L_vec) == 2
    if pq == 2
        xlim([0.78    1.18])
        ylim([-.15 .15])
    elseif pq == 1
        xlim([0.78    1.22])
        ylim([-.165 .165])
    end
elseif length(L_vec) == 1 && L_vec(1) == 1
    if  moon_int_ext == 1
        xlim([0.74    1.14])
        ylim([-.15 .15])
    elseif moon_int_ext == 2
        xlim([-1.27747324211778,1.763664018512872])
        ylim([-1.31892361678818,1.283203757861435])
    end
elseif length(L_vec) == 1 && L_vec(1) == 2
    if moon_int_ext == 1
        xlim([0.9    1.3])
        ylim([-.15 .15])
    elseif moon_int_ext == 2
        xlim([-4.1  4.1])
        ylim([-3.075 3.075])
    end
end


%% Intersection part begins here
% Define colors for the intersections
color_j =  ['g', 'm', "#4DBEEE", "#7E2F8E"];

for j = length(color_j) + 1 : 100
     color_j(j) = 'y';
end

%% L1 and L2
if (connection == 1) && (length(L_vec) == 2)

    %% Find the intersection points
    figure(2)
    hold on


    if pq == 2
        [y_intersect, vy_intersect] = polyxpoly(y2u,vy2u, y2s,vy2s);
    elseif pq == 1
        [y_intersect, vy_intersect] = polyxpoly(y1u,vy1u, y1s,vy1s);
    end

    if ~isempty(y_intersect)
        for j = 1: length(y_intersect)
            A(j) = scatter(y_intersect(j), vy_intersect(j), 'o', 'filled', 'MarkerFaceColor', color_j(j), 'MarkerEdgeColor', 'k'); %;color_j(j));
        end
    end

    if ~isempty(y_intersect)
        if length(y_intersect) == 1
            legend([A(1)],'$A = (y_A, \dot{y}_A)$','interpreter', 'latex');
        elseif length(y_intersect) == 2
            legend([A(1), A(2)],'$A = (y_A, \dot{y}_A)$', '$B = (y_B, \dot{y}_B)$' ,'interpreter', 'latex');
        end
    end

    % Adjust aspect ratio
    if pq == 2
        daspect([1 25 1])
        pbaspect([4 3 1])
    elseif pq == 1
        daspect([1 35 1])
        pbaspect([4 3 1])
    end


    text(-.03,  2,' $\Gamma^{u,1}_{L_1}$','interpreter', 'latex')
    text( .05,  2,' $\Gamma^{u,2}_{L_1}$','interpreter', 'latex')
    text(-.05,-.5,' $\Gamma^{s,1}_{L_2}$','interpreter', 'latex')
    text( .05, .5,' $\Gamma^{s,2}_{L_2}$','interpreter', 'latex')

    title(['Poincar\''e map at $x = 1-\mu, \quad \mathcal{C} =', num2str(Cj),'$'],'interpreter', 'latex') %`

    match_LaTeX_fonts(gcf)

    %% Plot the Heteroclinic connections
    figure(1)
    hold on

    if ~isempty(y_intersect)

        f_vx_intersect1 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(1), 0, vx, vy_intersect(1), 0]) - Cj;
        f_vx_intersect2 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(2), 0, vx, vy_intersect(2), 0]) - Cj;

        vxguess = PC2s(end,4);
        vx_intersect(1) = fzero(f_vx_intersect1, vxguess);
        vx_intersect(2) = fzero(f_vx_intersect2, vxguess);

        if pq == 1 && L_vec(1) == 1
            vx_intersect = - vx_intersect;
        end

        tspan_et = [0, 1.5*T];
        X0_et1 = [1-mu, y_intersect(1), 0, vx_intersect(1), vy_intersect(1), 0];
        X0_et2 = [1-mu, y_intersect(2), 0, vx_intersect(2), vy_intersect(2), 0];

        [t_et1s,X_et1s]=ode89(@CR3BP_eom,tspan_et,X0_et1,options);
        [t_et1u,X_et1u]=ode89(@CR3BP_eom,-tspan_et,X0_et1,options);

        [t_et2s,X_et2s]=ode89(@CR3BP_eom,tspan_et,X0_et2,options);
        [t_et2u,X_et2u]=ode89(@CR3BP_eom,-tspan_et,X0_et2,options);

        %% Cut Heteroclinic orbit to the closest approach to a Lyapunov orbits
        if L_vec(1) == 1
            iet1s = closest_approach(t_et1s,X_et1s, t_L2, X_L2); X_et1s = X_et1s(1:iet1s,:);
            iet1u = closest_approach(t_et1u,X_et1u, t_L1, X_L1); X_et1u = X_et1u(1:iet1u,:);
            iet2s = closest_approach(t_et2s,X_et2s, t_L2, X_L2); X_et2s = X_et2s(1:iet2s,:);
            iet2u = closest_approach(t_et2u,X_et2u, t_L1, X_L1); X_et2u = X_et2u(1:iet2u,:);
        else
            iet1s = closest_approach(t_et1s,X_et1s, t_L1, X_L1); X_et1s = X_et1s(1:iet1s,:);
            iet1u = closest_approach(t_et1u,X_et1u, t_L2, X_L2); X_et1u = X_et1u(1:iet1u,:);
            iet2s = closest_approach(t_et2s,X_et2s, t_L1, X_L1); X_et2s = X_et2s(1:iet2s,:);
            iet2u = closest_approach(t_et2u,X_et2u, t_L2, X_L2); X_et2u = X_et2u(1:iet2u,:);
        end


        if length(y_intersect) >= 1
            heteroclinic1s = plot3(X_et1s(:,1),X_et1s(:,2),X_et1s(:,3),'-','color',color_j(1),'LineWidth', sz);
            heteroclinic1u = plot3(X_et1u(:,1),X_et1u(:,2),X_et1u(:,3),'-','color',color_j(1),'LineWidth', sz);
        end
        if length(y_intersect) >= 2
            heteroclinic2s = plot3(X_et2s(:,1),X_et2s(:,2),X_et2s(:,3),'-','color',color_j(2),'LineWidth', sz);
            heteroclinic2u = plot3(X_et2u(:,1),X_et2u(:,2),X_et2u(:,3),'-','color',color_j(2),'LineWidth', sz);
        end

    end

    text(.95, -.1,'$W_{L_1}^u$','interpreter', 'latex')
    text(.95,  .1,'$W_{L_1}^s$','interpreter', 'latex')
    text(1.0,  .1,'$W_{L_2}^u$','interpreter', 'latex')
    text(1.05,-.1,'$W_{L_2}^s$','interpreter', 'latex')

    % Plot Lyapunov orbits again
    orbitL1 = plot3(X_L1(:,1),X_L1(:,2),X_L1(:,3),'-','color','k','LineWidth', sz);
    orbitL2 = plot3(X_L2(:,1),X_L2(:,2),X_L2(:,3),'-','color','k','LineWidth', sz);


    if ~isempty(y_intersect)
        legend([orbitL1, heteroclinic1s, heteroclinic2s], 'Lyapunov orbit', '$\varphi(\mathbf{x}_A,t)$', '$\varphi(\mathbf{x}_B,t)$' ,'interpreter', 'latex');
    end

    match_LaTeX_fonts(gcf)


    %% L2
elseif (connection == 1) && (length(L_vec) == 1) && (L_vec(1) == 2)

    % Find the intersection points
    figure(2)
    hold on

    if moon_int_ext == 1
        [y_intersect, vy_intersect] = polyxpoly(y1u,vy1u, y2s,vy2s);
    elseif moon_int_ext == 2
        [y_intersect, vy_intersect] = polyxpoly(y1u,vy1u, y1s,vy1s);
    end

    if ~isempty(y_intersect)
        for j = 1: length(y_intersect)
            A(j) = scatter(y_intersect(j), vy_intersect(j), 'o', 'filled', 'MarkerFaceColor', color_j(j), 'MarkerEdgeColor', 'k'); 
        end
    end

    if ~isempty(y_intersect) && moon_int_ext == 1
        if length(y_intersect) == 1
            legend([A(1)],'$A = (y_A, \dot{y}_A)$','interpreter', 'latex');
        elseif length(y_intersect) == 2
            legend([A(1), A(2)],'$A = (y_A, \dot{y}_A)$', '$B = (y_B, \dot{y}_B)$' ,'interpreter', 'latex');
        end
    elseif ~isempty(y_intersect) && moon_int_ext == 2
        if length(y_intersect) == 1
            legend([A(1)],'$A = (x_A, \dot{x}_A)$','interpreter', 'latex');
        elseif length(y_intersect) == 2
            legend([A(1), A(2)],'$A = (x_A, \dot{x}_A)$', '$B = (x_B, \dot{x}_B)$' ,'interpreter', 'latex');
        elseif length(y_intersect) == 3
            legend([A(1), A(2),A(3)],'$A = (x_A, \dot{x}_A)$', '$B = (x_B, \dot{x}_B)$', '$C = (x_C, \dot{x}_C)$' ,'interpreter', 'latex');
        elseif length(y_intersect) == 4
            legend([A(1), A(2), A(3), A(4)],'$A = (x_A, \dot{x}_A)$', '$B = (x_B, \dot{x}_B)$', '$C = (x_C, \dot{x}_C)$', '$D = (x_D, \dot{x}_D)$','interpreter', 'latex');
        end
    end

    % Adjust aspect ratio
    if moon_int_ext == 1
        daspect([1 10 1])
        text(.02,  -.2,' $\Gamma^{u,1}_{L_2}$','interpreter', 'latex')
        text(.06, -.5,' $\Gamma^{s,2}_{L_2}$','interpreter', 'latex')
        title(['Poincar\''e map at $x = 1-\mu, \quad \mathcal{C} =', num2str(Cj),'$'],'interpreter', 'latex') %`
    elseif moon_int_ext == 2
        daspect([2 1 1])
        text(-2,  .2,' $\Gamma^{u,1}_{L_2}$','interpreter', 'latex')
        text(-2, -.2,' $\Gamma^{s,1}_{L_2}$','interpreter', 'latex')
        title(['Poincar\''e map at $y = 0, \quad \mathcal{C} =', num2str(Cj),'$'],'interpreter', 'latex') %`
    end

    pbaspect([4 3 1])

    match_LaTeX_fonts(gcf)

    % Plot the Heteroclinic connections
    figure(1)
    hold on

    if ~isempty(y_intersect) && moon_int_ext == 1
        f_vx_intersect1 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(1), 0, vx, vy_intersect(1), 0]) - Cj;
        f_vx_intersect2 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(2), 0, vx, vy_intersect(2), 0]) - Cj;

        vxguess = PC2s(end,4);
        % Careful here! vx is determined only up to its modulus in this way, might need to change sign
        vx_intersect(1) = fzero(f_vx_intersect1, vxguess);
        vx_intersect(2) = fzero(f_vx_intersect2, vxguess);

        tspan_et = [0, 1.5*T];
        X0_et1 = [1-mu, y_intersect(1), 0, vx_intersect(1), vy_intersect(1), 0];
        X0_et2 = [1-mu, y_intersect(2), 0, vx_intersect(2), vy_intersect(2), 0];

        [t_et1s,X_et1s]=ode89(@CR3BP_eom,tspan_et,X0_et1,options);
        [t_et1u,X_et1u]=ode89(@CR3BP_eom,-tspan_et,X0_et1,options);

        [t_et2s,X_et2s]=ode89(@CR3BP_eom,tspan_et,X0_et2,options);
        [t_et2u,X_et2u]=ode89(@CR3BP_eom,-tspan_et,X0_et2,options);

        % Cut Heteroclinic orbit to the closest approach to a Lyapunov orbits
        iet1s = closest_approach(t_et1s,X_et1s, t_L2, X_L2); X_et1s = X_et1s(1:iet1s,:);
        iet1u = closest_approach(t_et1u,X_et1u, t_L2, X_L2); X_et1u = X_et1u(1:iet1u,:);
        iet2s = closest_approach(t_et2s,X_et2s, t_L2, X_L2); X_et2s = X_et2s(1:iet2s,:);
        iet2u = closest_approach(t_et2u,X_et2u, t_L2, X_L2); X_et2u = X_et2u(1:iet2u,:);


        if length(y_intersect) >= 1
            heteroclinic1s = plot3(X_et1s(:,1),X_et1s(:,2),X_et1s(:,3),'-','color',color_j(1),'LineWidth', sz);
            heteroclinic1u = plot3(X_et1u(:,1),X_et1u(:,2),X_et1u(:,3),'-','color',color_j(1),'LineWidth', sz);
        end
        if length(y_intersect) >= 2
            heteroclinic2s = plot3(X_et2s(:,1),X_et2s(:,2),X_et2s(:,3),'-','color',color_j(2),'LineWidth', sz);
            heteroclinic2u = plot3(X_et2u(:,1),X_et2u(:,2),X_et2u(:,3),'-','color',color_j(2),'LineWidth', sz);
        end


        text(1.05, .1,'$W_{L_2}^u$','interpreter', 'latex')
        text(1.05,-.1,'$W_{L_2}^s$','interpreter', 'latex')

        % Plot Lyapunov orbits again
        orbitL2 = plot3(X_L2(:,1),X_L2(:,2),X_L2(:,3),'-','color','k','LineWidth', sz);

        match_LaTeX_fonts(gcf)

        legend([orbitL2, heteroclinic1s, heteroclinic2s], 'Lyapunov orbit', '$\varphi(\mathbf{x}_A,t)$', '$\varphi(\mathbf{x}_B,t)$' ,'interpreter', 'latex');

    elseif ~isempty(y_intersect) && moon_int_ext == 2
        f_vx_intersect1 = @(vx) Jacobi_constant(mu,[y_intersect(1), 0, 0, vy_intersect(1), vx,  0]) - Cj;
        f_vx_intersect2 = @(vx) Jacobi_constant(mu,[y_intersect(2), 0, 0, vy_intersect(2), vx,  0]) - Cj;
        f_vx_intersect3 = @(vx) Jacobi_constant(mu,[y_intersect(3), 0, 0, vy_intersect(3), vx,  0]) - Cj;
        f_vx_intersect4 = @(vx) Jacobi_constant(mu,[y_intersect(4), 0, 0, vy_intersect(4), vx,  0]) - Cj;
        

        vxguess = PC2s(end,5);
        % Careful here! vx is determined only up to its modulus in this way, might need to change sign
        vx_intersect(1) = fzero(f_vx_intersect1, vxguess);
        vx_intersect(2) = fzero(f_vx_intersect2, vxguess);
        vx_intersect(3) = fzero(f_vx_intersect3, vxguess);
        vx_intersect(4) = fzero(f_vx_intersect4, vxguess);
  
        X0_et1 = [y_intersect(1), 0, 0, vy_intersect(1), -vx_intersect(1),  0];
        X0_et2 = [y_intersect(2), 0, 0, vy_intersect(2), -vx_intersect(2),  0];
        X0_et3 = [y_intersect(3), 0, 0, vy_intersect(3), -vx_intersect(3),  0];
        X0_et4 = [y_intersect(4), 0, 0, vy_intersect(4), -vx_intersect(4),  0];

        tspan_et = [0, 10*T];
        [t_et1s,X_et1s]=ode89(@CR3BP_eom,tspan_et,X0_et1,options);
        [t_et1u,X_et1u]=ode89(@CR3BP_eom,-tspan_et,X0_et1,options);
        [t_et2s,X_et2s]=ode89(@CR3BP_eom,tspan_et,X0_et2,options);
        [t_et2u,X_et2u]=ode89(@CR3BP_eom,-tspan_et,X0_et2,options);

        [t_et3s,X_et3s]=ode89(@CR3BP_eom,tspan_et,X0_et3,options);
        [t_et3u,X_et3u]=ode89(@CR3BP_eom,-tspan_et,X0_et3,options);
        [t_et4s,X_et4s]=ode89(@CR3BP_eom,tspan_et,X0_et4,options);
        [t_et4u,X_et4u]=ode89(@CR3BP_eom,-tspan_et,X0_et4,options);


        % Cut Heteroclinic orbit to the closest approach to a Lyapunov orbits
        iet1s = closest_approach(t_et1s,X_et1s, t_L2, X_L2); X_et1s = X_et1s(1:iet1s,:);
        iet1u = closest_approach(t_et1u,X_et1u, t_L2, X_L2); X_et1u = X_et1u(1:iet1u,:);
        iet2s = closest_approach(t_et2s,X_et2s, t_L2, X_L2); X_et2s = X_et2s(1:iet2s,:);
        iet2u = closest_approach(t_et2u,X_et2u, t_L2, X_L2); X_et2u = X_et2u(1:iet2u,:);
        iet3s = closest_approach(t_et3s,X_et3s, t_L2, X_L2); X_et3s = X_et3s(1:iet3s,:);
        iet3u = closest_approach(t_et3u,X_et3u, t_L2, X_L2); X_et3u = X_et3u(1:iet3u,:);
        iet4s = closest_approach(t_et4s,X_et4s, t_L2, X_L2); X_et4s = X_et4s(1:iet4s,:);
        iet4u = closest_approach(t_et4u,X_et4u, t_L2, X_L2); X_et4u = X_et4u(1:iet4u,:);
        

        if length(y_intersect) >= 1
            heteroclinic1s = plot3(X_et1s(:,1),X_et1s(:,2),X_et1s(:,3),'-','color',color_j(1),'LineWidth', sz);
            heteroclinic1u = plot3(X_et1u(:,1),X_et1u(:,2),X_et1u(:,3),'-','color',color_j(1),'LineWidth', sz);
        end
        if length(y_intersect) >= 2
            heteroclinic2s = plot3(X_et2s(:,1),X_et2s(:,2),X_et2s(:,3),'-','color',color_j(2),'LineWidth', sz);
            heteroclinic2u = plot3(X_et2u(:,1),X_et2u(:,2),X_et2u(:,3),'-','color',color_j(2),'LineWidth', sz);
        end
        if length(y_intersect) >= 3
            heteroclinic3s = plot3(X_et3s(:,1),X_et3s(:,2),X_et3s(:,3),'-','color',color_j(3),'LineWidth', sz);
            heteroclinic3u = plot3(X_et3u(:,1),X_et3u(:,2),X_et3u(:,3),'-','color',color_j(3),'LineWidth', sz);
        end
        if length(y_intersect) >= 4
            heteroclinic4s = plot3(X_et4s(:,1),X_et4s(:,2),X_et4s(:,3),'-','color',color_j(4),'LineWidth', sz);
            heteroclinic4u = plot3(X_et4u(:,1),X_et4u(:,2),X_et4u(:,3),'-','color',color_j(4),'LineWidth', sz);
        end


        text(1.05, .1,'$W_{L_2}^u$','interpreter', 'latex')
        text(1.05,-.1,'$W_{L_2}^s$','interpreter', 'latex')

        % Plot Lyapunov orbits again
        orbitL2 = plot3(X_L2(:,1),X_L2(:,2),X_L2(:,3),'-','color','k','LineWidth', sz);

        match_LaTeX_fonts(gcf)

        legend([orbitL2, heteroclinic1s, heteroclinic2s, heteroclinic3s, heteroclinic4s],...
            'Lyapunov orbit', '$\varphi(\mathbf{x}_A,t)$', '$\varphi(\mathbf{x}_B,t)$', '$\varphi(\mathbf{x}_C,t)$', '$\varphi(\mathbf{x}_D,t)$' ,'interpreter', 'latex');

    end

    %% L1
elseif (connection == 1) && (length(L_vec) == 1) && (L_vec(1) == 1)

    % Find the intersection points
    figure(2)
    hold on

    if moon_int_ext == 1
        [y_intersect, vy_intersect] = polyxpoly(y1u,vy1u, y2s,vy2s);
    elseif moon_int_ext == 2
        [y_intersect, vy_intersect] = polyxpoly(y1u,vy1u, y1s,vy1s);
    end


    if ~isempty(y_intersect)
        for j = 1: length(y_intersect)
            A(j) = scatter(y_intersect(j), vy_intersect(j), 'o', 'filled', 'MarkerFaceColor', color_j(j), 'MarkerEdgeColor', 'k'); 
        end
    end

    if ~isempty(y_intersect) && moon_int_ext == 1
        if length(y_intersect) == 1
            legend([A(1)],'$A = (y_A, \dot{y}_A)$','interpreter', 'latex');
        elseif length(y_intersect) == 2
            legend([A(1), A(2)],'$A = (y_A, \dot{y}_A)$', '$B = (y_B, \dot{y}_B)$' ,'interpreter', 'latex');
        end
    elseif ~isempty(y_intersect) && moon_int_ext == 2
        if length(y_intersect) == 1
            legend([A(1)],'$A = (x_A, \dot{x}_A)$','interpreter', 'latex');
        elseif length(y_intersect) == 2
            legend([A(1), A(2)],'$A = (x_A, \dot{x}_A)$', '$B = (x_B, \dot{x}_B)$' ,'interpreter', 'latex');
        elseif length(y_intersect) == 3
            legend([A(1), A(2),A(3)],'$A = (x_A, \dot{x}_A)$', '$B = (x_B, \dot{x}_B)$', '$C = (x_C, \dot{x}_C)$' ,'interpreter', 'latex');
        elseif length(y_intersect) == 4
            legend([A(1), A(2), A(3), A(4)],'$A = (x_A, \dot{x}_A)$', '$B = (x_B, \dot{x}_B)$', '$C = (x_C, \dot{x}_C)$', '$D = (x_D, \dot{x}_D)$','interpreter', 'latex');
        end
    end

    
    

    % Adjust aspect ratio
    if moon_int_ext == 1
        daspect([1 25 1])
        text(-.03,  .1,' $\Gamma^{u,1}_{L_1}$','interpreter', 'latex')
        text(-.04, .6,' $\Gamma^{s,2}_{L_1}$','interpreter', 'latex')
        title(['Poincar\''e map at $x = 1-\mu, \quad \mathcal{C} =', num2str(Cj),'$'],'interpreter', 'latex') %`
    elseif moon_int_ext == 2
        daspect([1 4 1])
        text(-.7,  .4,' $\Gamma^{s,1}_{L_1}$','interpreter', 'latex')
        text(-.7, -.4,' $\Gamma^{u,1}_{L_1}$','interpreter', 'latex')
        title(['Poincar\''e map at $y = 0, \quad \mathcal{C} =', num2str(Cj),'$'],'interpreter', 'latex') %`
    end

    pbaspect([4 3 1])

    
    match_LaTeX_fonts(gcf)

    % Plot the Heteroclinic connections
    figure(1)
    hold on

    if ~isempty(y_intersect) && moon_int_ext == 1
        f_vx_intersect1 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(1), 0, vx, vy_intersect(1), 0]) - Cj;
        f_vx_intersect2 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(2), 0, vx, vy_intersect(2), 0]) - Cj;

        vxguess = PC2s(end,4);
        % Careful here! vx is determined only up to its modulus in this way, might need to change sign
        vx_intersect(1) = fzero(f_vx_intersect1, vxguess);
        vx_intersect(2) = fzero(f_vx_intersect2, vxguess);

        tspan_et = [0, 1.5*T];
        X0_et1 = [1-mu, y_intersect(1), 0, vx_intersect(1), vy_intersect(1), 0];
        X0_et2 = [1-mu, y_intersect(2), 0, vx_intersect(2), vy_intersect(2), 0];

        [t_et1s,X_et1s]=ode89(@CR3BP_eom,tspan_et,X0_et1,options);
        [t_et1u,X_et1u]=ode89(@CR3BP_eom,-tspan_et,X0_et1,options);

        [t_et2s,X_et2s]=ode89(@CR3BP_eom,tspan_et,X0_et2,options);
        [t_et2u,X_et2u]=ode89(@CR3BP_eom,-tspan_et,X0_et2,options);

        % Cut Heteroclinic orbit to the closest approach to a Lyapunov orbits
        iet1s = closest_approach(t_et1s,X_et1s, t_L1, X_L1); X_et1s = X_et1s(1:iet1s,:);
        iet1u = closest_approach(t_et1u,X_et1u, t_L1, X_L1); X_et1u = X_et1u(1:iet1u,:);
        iet2s = closest_approach(t_et2s,X_et2s, t_L1, X_L1); X_et2s = X_et2s(1:iet2s,:);
        iet2u = closest_approach(t_et2u,X_et2u, t_L1, X_L1); X_et2u = X_et2u(1:iet2u,:);


        if length(y_intersect) >= 1
            heteroclinic1s = plot3(X_et1s(:,1),X_et1s(:,2),X_et1s(:,3),'-','color',color_j(1),'LineWidth', sz);
            heteroclinic1u = plot3(X_et1u(:,1),X_et1u(:,2),X_et1u(:,3),'-','color',color_j(1),'LineWidth', sz);
        end
        if length(y_intersect) >= 2
            heteroclinic2s = plot3(X_et2s(:,1),X_et2s(:,2),X_et2s(:,3),'-','color',color_j(2),'LineWidth', sz);
            heteroclinic2u = plot3(X_et2u(:,1),X_et2u(:,2),X_et2u(:,3),'-','color',color_j(2),'LineWidth', sz);
        end


        text(.95, -.1,'$W_{L_1}^u$','interpreter', 'latex')
        text(.95,  .1,'$W_{L_1}^s$','interpreter', 'latex')

        % Plot Lyapunov orbits again
        orbitL1 = plot3(X_L1(:,1),X_L1(:,2),X_L1(:,3),'-','color','k','LineWidth', sz);

        match_LaTeX_fonts(gcf)

        legend([orbitL1, heteroclinic1s, heteroclinic2s], 'Lyapunov orbit', '$\varphi(\mathbf{x}_A,t)$', '$\varphi(\mathbf{x}_B,t)$' ,'interpreter', 'latex');
    elseif ~isempty(y_intersect) && moon_int_ext == 2

        if L == 2
            tspan_et = [0, 10*T];
        elseif L == 1
            tspan_et = [0, 5*T];
        end

        f_vx_intersect1 = @(vx) Jacobi_constant(mu,[y_intersect(1), 0, 0, vy_intersect(1), vx,  0]) - Cj;
        f_vx_intersect2 = @(vx) Jacobi_constant(mu,[y_intersect(2), 0, 0, vy_intersect(2), vx,  0]) - Cj;
        f_vx_intersect3 = @(vx) Jacobi_constant(mu,[y_intersect(3), 0, 0, vy_intersect(3), vx,  0]) - Cj;
        f_vx_intersect4 = @(vx) Jacobi_constant(mu,[y_intersect(4), 0, 0, vy_intersect(4), vx,  0]) - Cj;
        
        vxguess = PC2s(end,5);
        % Careful here! vx is determined only up to its modulus in this way, might need to change sign
        vx_intersect(1) = fzero(f_vx_intersect1, vxguess);
        vx_intersect(2) = fzero(f_vx_intersect2, vxguess);
        vx_intersect(3) = fzero(f_vx_intersect3, vxguess);
        vx_intersect(4) = fzero(f_vx_intersect4, vxguess);
     
        X0_et1 = [y_intersect(1), 0, 0, vy_intersect(1), vx_intersect(1),  0];
        X0_et2 = [y_intersect(2), 0, 0, vy_intersect(2), vx_intersect(2),  0];
        X0_et3 = [y_intersect(3), 0, 0, vy_intersect(3), vx_intersect(3),  0];
        X0_et4 = [y_intersect(4), 0, 0, vy_intersect(4), vx_intersect(4),  0];

        

        [t_et1s,X_et1s]=ode89(@CR3BP_eom,tspan_et,X0_et1,options);
        [t_et1u,X_et1u]=ode89(@CR3BP_eom,-tspan_et,X0_et1,options);
        [t_et2s,X_et2s]=ode89(@CR3BP_eom,tspan_et,X0_et2,options);
        [t_et2u,X_et2u]=ode89(@CR3BP_eom,-tspan_et,X0_et2,options);

        [t_et3s,X_et3s]=ode89(@CR3BP_eom,tspan_et,X0_et3,options);
        [t_et3u,X_et3u]=ode89(@CR3BP_eom,-tspan_et,X0_et3,options);
        [t_et4s,X_et4s]=ode89(@CR3BP_eom,tspan_et,X0_et4,options);
        [t_et4u,X_et4u]=ode89(@CR3BP_eom,-tspan_et,X0_et4,options);
   
        if L == 2;     t_L = t_L2; X_L = X_L2;
        elseif L == 1; t_L = t_L1; X_L = X_L1;
        end
        % Cut Heteroclinic orbit to the closest approach to a Lyapunov orbits
        iet1s = closest_approach(t_et1s,X_et1s, t_L, X_L); X_et1s = X_et1s(1:iet1s,:);
        iet1u = closest_approach(t_et1u,X_et1u, t_L, X_L); X_et1u = X_et1u(1:iet1u,:);
        iet2s = closest_approach(t_et2s,X_et2s, t_L, X_L); X_et2s = X_et2s(1:iet2s,:);
        iet2u = closest_approach(t_et2u,X_et2u, t_L, X_L); X_et2u = X_et2u(1:iet2u,:);
        iet3s = closest_approach(t_et3s,X_et3s, t_L, X_L); X_et3s = X_et3s(1:iet3s,:);
        iet3u = closest_approach(t_et3u,X_et3u, t_L, X_L); X_et3u = X_et3u(1:iet3u,:);
        iet4s = closest_approach(t_et4s,X_et4s, t_L, X_L); X_et4s = X_et4s(1:iet4s,:);
        iet4u = closest_approach(t_et4u,X_et4u, t_L, X_L); X_et4u = X_et4u(1:iet4u,:);
        

        if length(y_intersect) >= 1
            heteroclinic1s = plot3(X_et1s(:,1),X_et1s(:,2),X_et1s(:,3),'-','color',color_j(1),'LineWidth', sz);
            heteroclinic1u = plot3(X_et1u(:,1),X_et1u(:,2),X_et1u(:,3),'-','color',color_j(1),'LineWidth', sz);
        end
        if length(y_intersect) >= 2
            heteroclinic2s = plot3(X_et2s(:,1),X_et2s(:,2),X_et2s(:,3),'-','color',color_j(2),'LineWidth', sz);
            heteroclinic2u = plot3(X_et2u(:,1),X_et2u(:,2),X_et2u(:,3),'-','color',color_j(2),'LineWidth', sz);
        end
        if length(y_intersect) >= 3
            heteroclinic3s = plot3(X_et3s(:,1),X_et3s(:,2),X_et3s(:,3),'-','color',color_j(3),'LineWidth', sz);
            heteroclinic3u = plot3(X_et3u(:,1),X_et3u(:,2),X_et3u(:,3),'-','color',color_j(3),'LineWidth', sz);
        end
        if length(y_intersect) >= 4
            heteroclinic4s = plot3(X_et4s(:,1),X_et4s(:,2),X_et4s(:,3),'-','color',color_j(4),'LineWidth', sz);
            heteroclinic4u = plot3(X_et4u(:,1),X_et4u(:,2),X_et4u(:,3),'-','color',color_j(4),'LineWidth', sz);
        end


        text(1.05, .1,'$W_{L_2}^u$','interpreter', 'latex')
        text(1.05,-.1,'$W_{L_2}^s$','interpreter', 'latex')

        % Plot Lyapunov orbits again
        orbitL2 = plot3(X_L(:,1),X_L(:,2),X_L(:,3),'-','color','k','LineWidth', sz);

        match_LaTeX_fonts(gcf)

        legend([orbitL2, heteroclinic1s, heteroclinic2s, heteroclinic3s, heteroclinic4s],...
            'Lyapunov orbit', '$\varphi(\mathbf{x}_A,t)$', '$\varphi(\mathbf{x}_B,t)$', '$\varphi(\mathbf{x}_C,t)$', '$\varphi(\mathbf{x}_D,t)$' ,'interpreter', 'latex');


    end
end


%% Plot also the corresponding symmetric transfers from L2 to L1
symm_transf = 1;

if symm_transf == 1 && length(L_vec) == 2

    figure(1)
    hold on
    X0_et1_symm = [1-mu, -y_intersect(1), 0, -vx_intersect(1), vy_intersect(1), 0];
    X0_et2_symm = [1-mu, -y_intersect(2), 0, -vx_intersect(2), vy_intersect(2), 0];

    [t_et1s_symm,X_et1s_symm]=ode89(@CR3BP_eom,tspan_et,X0_et1_symm,options);
    [t_et1u_symm,X_et1u_symm]=ode89(@CR3BP_eom,-tspan_et,X0_et1_symm,options);

    [t_et2s_symm,X_et2s_symm]=ode89(@CR3BP_eom,tspan_et,X0_et2_symm,options);
    [t_et2u_symm,X_et2u_symm]=ode89(@CR3BP_eom,-tspan_et,X0_et2_symm,options);

    iet1s_symm = closest_approach(t_et1s_symm,X_et1s_symm, t_L1, X_L1); X_et1s_symm = X_et1s_symm(1:iet1s_symm,:);
    iet1u_symm = closest_approach(t_et1u_symm,X_et1u_symm, t_L2, X_L2); X_et1u_symm = X_et1u_symm(1:iet1u_symm,:);
    iet2s_symm = closest_approach(t_et2s_symm,X_et2s_symm, t_L1, X_L1); X_et2s_symm = X_et2s_symm(1:iet2s_symm,:);
    iet2u_symm = closest_approach(t_et2u_symm,X_et2u_symm, t_L2, X_L2); X_et2u_symm = X_et2u_symm(1:iet2u_symm,:);

    if ~isempty(y_intersect)
        if length(y_intersect) >= 1

            heteroclinic1s_symm = plot3(X_et1s_symm(:,1),X_et1s_symm(:,2),X_et1s_symm(:,3),'--','color',color_j(1),'LineWidth', 2);
            heteroclinic1u_symm = plot3(X_et1u_symm(:,1),X_et1u_symm(:,2),X_et1u_symm(:,3),'--','color',color_j(1),'LineWidth', 2);

        end
        if length(y_intersect) >= 2

            heteroclinic2s_symm = plot3(X_et2s_symm(:,1),X_et2s_symm(:,2),X_et2s_symm(:,3),'--','color',color_j(2),'LineWidth', 2);
            heteroclinic2u_symm = plot3(X_et2u_symm(:,1),X_et2u_symm(:,2),X_et2u_symm(:,3),'--','color',color_j(2),'LineWidth', 2);
        end
    end


end
