%% Invariant manifolds of Halo orbits, Poicaré cuts and Homoclinic/Heteroclinic connections
% the code was written for Lyapunov orbits, and this is just an adapted
% version, hence not everything will work very well
close all
clear all

global mu options

load_config;
data_folder = config.folder;
mu = config.mu;


% Initialize tolerances
ode_tol = 1e-10;
tstep = 1e-3; %initial time step for myRK4 inside Poincare_finder.m
tol_cross = 1e-8; % tolerance of plane crossing inside Poincare_finder.m, (avoid lower tolerances for speed)

options=odeset('RelTol',ode_tol,'AbsTol',ode_tol);

%% Number of trajectories
N = 50; 

%% Choose L1 or L2 Halo Homoclinic or Heteroclinic from Li to Lj ([i, j]), i,j = 1,2
% this script can only compute (1,2)-Homoclinic, or (1,1)/(2,2)-Heteroclinic
% Choose among: L_vec = 1, 2, [1 2], [2 1]
L_vec = [1 2];


%% Choose (p,q): 
% pq = 1, for (1-1)-Heteroclinic,
% pq = 2, for (1,2)-Homoclinic and (2,2)-Heteroclinic
pq = 2;

%% Compute Heteroclinic/Homoclinic connection if it exists (1), or only invariant manifolds (0)
% Choose: connection = 0 if you want manifolds only
connection = 0;

%% Choose Lagrangian point: L1, L2, L3
%L = 1 for L1, L = 2 for L2

for Lns = L_vec

    L = abs(Lns);
    if Lns < 0
        NS = 2;
    else 
        NS = 1;
    end

    if abs(Lns) == 1
        load(fullfile(data_folder, "Halo_family_north_L1.mat")); 
       
    elseif abs(Lns) == 2
        load(fullfile(data_folder, "Halo_family_north_L2.mat")); 
      
    end

    if NS == 2
        Halo_family = symmetries_CR3BP(Halo_family, 1);
    end

   

    %% Choose orbit based on Jacobi constant or use default values
    % For Heteroclinic:  C = 3.169125 no intersection but extremely close, C = 3.15975 still 2 intersections, below gets stuck
    % For Homoclinic L1: C = 3.182
    % For Homoclinic L2: C = 3.165
    Cj = 3.1; default = 0;


    % Compute L1 and L2 Halo orbits with the same Jacobi constant
    if length(L_vec) == 2
        if L == 1
            [X0, T, Cj_true] = Jacobi_DC_Halo(Cj, L, NS);
        elseif L == 2
            [X0, T, Cj_true] = Jacobi_DC_Halo(Cj, L, NS);
        end
    elseif length(L_vec) == 1
        [index_Cj] = Jacobi_closest_finder(Cj, L, "Halo");
        Cj_true(L) = Halo_Jacobi(index_Cj,:);
        X0 = Halo_family(index_Cj,:);
        T = Halo_period(index_Cj);
    end

    tspan_lin = linspace(0,T,5e3);
    [t_Li,X_Li]=ode89(@CR3BP_eom,tspan_lin,X0,options);

    if Lns == L_vec(1)
        t_L1 = t_Li; X_L1 = X_Li;
    elseif Lns == L_vec(2)
        t_L2 = t_Li; X_L2 = X_Li;
    end

    [vs,vu,D] = manifold_eig(T, X0);

    if length(D) == 2
        fprintf('P.O. has 1 unstable/stable pair of eigenvalues: D = %.2f, 1/D = %.4f  \n', D(2), D(1));
    elseif length(D) == 4
        fprintf('P.O. has 2 unstable/stable pairs of eigenvalues: D1 = %.2f, 1/D1 = %.4f D2 = %.2f, 1/D2 = %.2f \n', D(4), D(1), D(3), D(2));
    end
    

    % Initialize Poincaré sections, for 1st and 2nd crossing
    PC1s = zeros(N,6); PC2s = zeros(N,6);
    PC1u = zeros(N,6); PC2u = zeros(N,6);

    %% Plot manifolds
    figure(1)
    hold on

    %Time span integration for the manifold
    tspanifold = [0 3*T];

    %% Main cycle
    nti = 1;
    for ti = 1 : floor(length(t_Li)/N) : length(t_Li)

        [vs,vu,D] = manifold_eig(T, X_Li(ti,:), 1);

        % if there are 2 stable and 2 unstable eigenvectors pick those corresponding to the largest D / smallest 1/D
        if length(D) == 4
            vs = vs(1,:); vu = vu(1,:);
        end

        eps = 1e-6; % as in Topputo (2015)

        % Compute stable branches
        X0_s1 = X_Li(ti,:) + eps * vs;
        X0_s2 = X_Li(ti,:) - eps * vs;
        [t_s1,X_s1]=ode89(@CR3BP_eom,-tspanifold,X0_s1,options);
        [t_s2,X_s2]=ode89(@CR3BP_eom,-tspanifold,X0_s2,options);

        % Compute unstable branches
        X0_u1 = X_Li(ti,:) + eps * vu;
        X0_u2 = X_Li(ti,:) - eps * vu;
        [t_u1,X_u1]=ode89(@CR3BP_eom,tspanifold,X0_u1,options);
        [t_u2,X_u2]=ode89(@CR3BP_eom,tspanifold,X0_u2,options);

        %% Compute Poincaré cuts

        % Poincaré plane: ax + by + cz = d given as plane_id = [a, b, c, d]
        % Moon plane: x = 1-mu,
        % Earth plane: x = mu

        n_cut = pq; %number of intersection we need for moon plane
        moon_plane_id = [1, 0, 0, 1-mu];
        is1 = Poincare_counter(moon_plane_id, n_cut, X_s1);
        is2 = Poincare_counter(moon_plane_id, n_cut, X_s2);
        iu1 = Poincare_counter(moon_plane_id, n_cut, X_u1);
        iu2 = Poincare_counter(moon_plane_id, n_cut, X_u2);

        % 1st Poicaré cut at Earth plane: x = -mu
        earth_plane_id = [1, 0, 0, -mu];
        ies1 =  Poincare_counter(earth_plane_id, 1, X_s1);
        ies2 =  Poincare_counter(earth_plane_id, 1, X_s2);
        ieu1 =  Poincare_counter(earth_plane_id, 1, X_u1);
        ieu2 =  Poincare_counter(earth_plane_id, 1, X_u2);

        %% Now we refine the 1st and 2nd crossing with the moon plane!
        bs = 10; % backward step in index as safety measure
        yb = .2; % restrict to crossings in the interior region

        if length(is1) >= pq && abs(X_s1(is1(1),2)) < yb
            for j = 1 : length(is1)
                [tf_vec_s1(j), Xtf_vec_s1(j,:)] = Poincare_finder(X_s1(is1(j)-bs,:), moon_plane_id, -tspanifold, tstep, tol_cross);
            end
        end
        if length(is2) >= pq && abs(X_s2(is2(1),2)) < yb
            for j = 1 : length(is2)
                [tf_vec_s2(j), Xtf_vec_s2(j,:)] = Poincare_finder(X_s2(is2(j)-bs,:), moon_plane_id, -tspanifold, tstep, tol_cross);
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

        fprintf('Manifold trajectory number %d computed \n', nti)

        %% Save the dynamical state at the 1st and 2nd Poincaré cut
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

        
        %% Cut at Earth and Moon planes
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
        


        %% Plot manifold trajectories (only N_plot of them)
        N_plot = min(50,N); % how many to plot
        if mod(nti, floor(N/N_plot)) == 0
            stab1 = plot3(X_s1(:,1),X_s1(:,2),X_s1(:,3),'-','color','r'); hold on
            stab2 = plot3(X_s2(:,1),X_s2(:,2),X_s2(:,3),'-','color','r');
            unstab1 = plot3(X_u1(:,1),X_u1(:,2),X_u1(:,3),'-','color','b');
            unstab2 = plot3(X_u2(:,1),X_u2(:,2),X_u2(:,3),'-','color','b');
        end

        nti = nti +1;
    end


    %% Plot Poincare cut at Moon plane in y, vy
    if connection == 1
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

        %cut_vars = [2,3]; 
        lw = 2;
        if length(L_vec) == 2
            if L == 1

                if L == L_vec(1)
                    unstab_cross1 = plot(PC1u(:,2),PC1u(:,3),'-','color','b',LineWidth=lw); %1st crossing
                    y1u = PC1u(:,2); z1u = PC1u(:,3);
                    v1u = PC1u(:,4:6);
                else
                    stab_cross1 = plot(PC1s(:,2),PC1s(:,3),'-','color','r',LineWidth=lw);
                    y1s = PC1s(:,2); z1s = PC1s(:,3);
                    v1s = PC1u(:,4:6);
                end

                if pq >= 2

                    if L == L_vec(1)
                        unstab_cross2 = plot(PC2u(:,2),PC2u(:,3),'-','color','b',LineWidth=lw); %2nd crossing
                        y2u = PC2u(:,2); z2u = PC2u(:,3);
                        v2u = PC2u(:,4:6);
                    else

                        stab_cross2 = plot(PC2s(:,2),PC2s(:,3),'-','color','r',LineWidth=lw);
                        y2s = PC2s(:,2); z2s = PC2s(:,3);
                        v2s = PC2s(:,4:6);

                    end
                end

            elseif L == 2


                if L == L_vec(2)
                    stab_cross1 = plot(PC1s(:,2),PC1s(:,3),'-','color','r',LineWidth=lw);
                    y1s = PC1s(:,2); z1s = PC1s(:,3);
                else
                    unstab_cross1 = plot(PC1u(:,2),PC1u(:,3),'-','color','b',LineWidth=lw); %1st crossing
                    y1u = PC1u(:,2); z1u = PC1u(:,3);
                end

                if pq >= 2
                    if L == L_vec(2)
                        stab_cross2 = plot(PC2s(:,2),PC2s(:,3),'-','color','r',LineWidth=lw);
                        y2s = PC2s(:,2); z2s = PC2s(:,3);
                    else
                        unstab_cross2 = plot(PC2u(:,2),PC2u(:,3),'-','color','b',LineWidth=lw); %2nd crossing
                        y2u = PC2u(:,2); z2u = PC2u(:,3);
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

            y1u = PC1u(:,2); z1u = PC1u(:,5);
            y1s = PC1s(:,2); z1s = PC1s(:,5);

            y2u = PC2u(:,2); z2u = PC2u(:,5);
            y2s = PC2s(:,2); z2s = PC2s(:,5);

        end

        xlabel('$y$','interpreter', 'latex');
        ylabel('$z$','interpreter', 'latex');
        %ylabel('$\dot{y}$','interpreter', 'latex');

    end

end


% Initialize orbits figure
figure(1)
hold on

% Text
text(0.53, -0.66, -0.075,'$W_{L_1}^s$','interpreter', 'latex')
text(0.63, -0.21, 0.52,'$W_{L_1}^u$','interpreter', 'latex')
text(1.5, -0.18, -0.19,'$W_{L_2}^u$','interpreter', 'latex')
text(1.41, 0.16, 0.41,'$W_{L_2}^s$','interpreter', 'latex')


sz = 3;

% Plot moon line
%xline(1-mu,'LineWidth', sz)

% Plot Lagrangian Points
lagrangian_plotter(mu,123)

% Plot Halo orbit
orbit = plot3(X_Li(:,1),X_Li(:,2),X_Li(:,3),'-','color','k','LineWidth', sz);

% Plot ZVS
%ZVC_plot(X0);
ZVS_plot(X0);


if length(L_vec) == 2 
    xlim([-.1, 1.7])
    zlim([-.2, .2])
    ylim([-.6, .85])
    view([30 30]);
elseif length(L_vec) == 1 && L_vec(1) == 1
    xlim([-.1, 1.2])
    zlim([-.15, .15])
    ylim([-.6, .6])
    view([30 30]);
elseif length(L_vec) == 1 && L_vec(1) == 2
    xlim([.8, 1.7])
    zlim([-.2, .2])
    ylim([-.85, .85])
    view([30 30]);
end


% Plot Halo orbits again
szo = 3;

    orbitL1 = plot3(X_L1(:,1),X_L1(:,2),X_L1(:,3),'-','color','k','LineWidth', szo);
if length(L_vec) == 2
    orbitL2 = plot3(X_L2(:,1),X_L2(:,2),X_L2(:,3),'-','color','k','LineWidth', szo);
end

legend(orbitL1, 'Halo orbit', 'Location', 'northeast','interpreter', 'latex');


%% Intersection part begins here
% Define colors for the intersections
color_j =  ['g', 'm', 'c', "#77AC30", "#4DBEEE","#EDB120", "#7E2F8E" ];

for j = length(color_j) : 100
    color_j(j) = 'y';
end

%% L1 and L2
if (connection == 1) && (length(L_vec) == 2)

    %% Find the intersection points
    figure(2)
    hold on


    if pq == 2
        [y_intersect, z_intersect] = polyxpoly(y2u,z2u, y2s,z2s);
    elseif pq == 1
        [y_intersect, z_intersect] = polyxpoly(y1u,z1u, y1s,z1s);
    end

    if ~isempty(y_intersect)
        for j = 1: length(y_intersect)
            A(j) = scatter(y_intersect(j), z_intersect(j), 'o', 'filled', 'MarkerFaceColor', color_j(j), 'MarkerEdgeColor', 'k'); %;color_j(j));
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


        tspan_et = [0, 1.5*T];
        X0_et1 = [1-mu, y_intersect(1), z_intersect(1), v1u];%???????
        X0_et2 = [1-mu, y_intersect(2), z_intersect(2), v1u];

        [t_et1s,X_et1s]=ode89(@CR3BP_eom,tspan_et,X0_et1,options);
        [t_et1u,X_et1u]=ode89(@CR3BP_eom,-tspan_et,X0_et1,options);

        [t_et2s,X_et2s]=ode89(@CR3BP_eom,tspan_et,X0_et2,options);
        [t_et2u,X_et2u]=ode89(@CR3BP_eom,-tspan_et,X0_et2,options);

        %% Cut Heteroclinic orbit to the closest approach to a Halo orbits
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

    % Plot Halo orbits again
    orbitL1 = plot3(X_L1(:,1),X_L1(:,2),X_L1(:,3),'-','color','k','LineWidth', sz);
    orbitL2 = plot3(X_L2(:,1),X_L2(:,2),X_L2(:,3),'-','color','k','LineWidth', sz);


    if ~isempty(y_intersect)
        legend([orbitL1, heteroclinic1s, heteroclinic2s], 'Halo orbit', '$\varphi(\mathbf{x}_A,t)$', '$\varphi(\mathbf{x}_B,t)$' ,'interpreter', 'latex');
    end

    match_LaTeX_fonts(gcf)


    %% L2
elseif (connection == 1) && (length(L_vec) == 1) && (L_vec(1) == 2)

    % Find the intersection points
    figure(2)
    hold on

    [y_intersect, z_intersect] = polyxpoly(y1u,z1u, y2s,z2s);

    if ~isempty(y_intersect)
        for j = 1: length(y_intersect)
            A(j) = scatter(y_intersect(j), z_intersect(j), 'o', 'filled', 'MarkerFaceColor', color_j(j), 'MarkerEdgeColor', 'k'); %;color_j(j));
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
    daspect([1 10 1])
    pbaspect([4 3 1])

    text(.02,  -.2,' $\Gamma^{u,1}_{L_2}$','interpreter', 'latex')
    text(.06, -.5,' $\Gamma^{s,2}_{L_2}$','interpreter', 'latex')

    title(['Poincar\''e map at $x = 1-\mu, \quad \mathcal{C} =', num2str(Cj),'$'],'interpreter', 'latex') %`

    match_LaTeX_fonts(gcf)

    % Plot the Heteroclinic connections
    figure(1)
    hold on

    if ~isempty(y_intersect)
        f_vx_intersect1 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(1), 0, vx, z_intersect(1), 0]) - Cj;
        f_vx_intersect2 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(2), 0, vx, z_intersect(2), 0]) - Cj;

        vxguess = PC2s(end,4);
        % Careful here! vx is determined only up to its modulus in this way, might need to change sign
        vx_intersect(1) = fzero(f_vx_intersect1, vxguess);
        vx_intersect(2) = fzero(f_vx_intersect2, vxguess);

        tspan_et = [0, 1.5*T];
        X0_et1 = [1-mu, y_intersect(1), 0, vx_intersect(1), z_intersect(1), 0];
        X0_et2 = [1-mu, y_intersect(2), 0, vx_intersect(2), z_intersect(2), 0];

        [t_et1s,X_et1s]=ode89(@CR3BP_eom,tspan_et,X0_et1,options);
        [t_et1u,X_et1u]=ode89(@CR3BP_eom,-tspan_et,X0_et1,options);

        [t_et2s,X_et2s]=ode89(@CR3BP_eom,tspan_et,X0_et2,options);
        [t_et2u,X_et2u]=ode89(@CR3BP_eom,-tspan_et,X0_et2,options);

        % Cut Heteroclinic orbit to the closest approach to a Halo orbits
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

        % Plot Halo orbits again
        orbitL2 = plot3(X_L2(:,1),X_L2(:,2),X_L2(:,3),'-','color','k','LineWidth', sz);

        match_LaTeX_fonts(gcf)

        legend([orbitL2, heteroclinic1s, heteroclinic2s], 'Halo orbit', '$\varphi(\mathbf{x}_A,t)$', '$\varphi(\mathbf{x}_B,t)$' ,'interpreter', 'latex');
    end

    %% L1
elseif (connection == 1) && (length(L_vec) == 1) && (L_vec(1) == 1)

    % Find the intersection points
    figure(2)
    hold on

    [y_intersect, z_intersect] = polyxpoly(y1u,z1u, y2s,z2s);


    if ~isempty(y_intersect)
        for j = 1: length(y_intersect)
            A(j) = scatter(y_intersect(j), z_intersect(j), 'o', 'filled', 'MarkerFaceColor', color_j(j), 'MarkerEdgeColor', 'k'); %;color_j(j));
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
    daspect([1 25 1])
    pbaspect([4 3 1])

    text(-.03,  .1,' $\Gamma^{u,1}_{L_1}$','interpreter', 'latex')
    text(-.04, .6,' $\Gamma^{s,2}_{L_1}$','interpreter', 'latex')

    title(['Poincar\''e map at $x = 1-\mu, \quad \mathcal{C} =', num2str(Cj),'$'],'interpreter', 'latex') %`

    match_LaTeX_fonts(gcf)

    % Plot the Heteroclinic connections
    figure(1)
    hold on

    if ~isempty(y_intersect)
        f_vx_intersect1 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(1), 0, vx, z_intersect(1), 0]) - Cj;
        f_vx_intersect2 = @(vx) Jacobi_constant(mu,[1-mu, y_intersect(2), 0, vx, z_intersect(2), 0]) - Cj;


        vxguess = PC2s(end,4);
        % Careful here! vx is determined only up to its modulus in this way, might need to change sign
        vx_intersect(1) = fzero(f_vx_intersect1, vxguess);
        vx_intersect(2) = fzero(f_vx_intersect2, vxguess);

        tspan_et = [0, 1.5*T];
        X0_et1 = [1-mu, y_intersect(1), 0, vx_intersect(1), z_intersect(1), 0];
        X0_et2 = [1-mu, y_intersect(2), 0, vx_intersect(2), z_intersect(2), 0];

        [t_et1s,X_et1s]=ode89(@CR3BP_eom,tspan_et,X0_et1,options);
        [t_et1u,X_et1u]=ode89(@CR3BP_eom,-tspan_et,X0_et1,options);

        [t_et2s,X_et2s]=ode89(@CR3BP_eom,tspan_et,X0_et2,options);
        [t_et2u,X_et2u]=ode89(@CR3BP_eom,-tspan_et,X0_et2,options);

        % Cut Heteroclinic orbit to the closest approach to a Halo orbits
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

        % Plot Halo orbits again
        orbitL1 = plot3(X_L1(:,1),X_L1(:,2),X_L1(:,3),'-','color','k','LineWidth', sz);

        match_LaTeX_fonts(gcf)

        legend([orbitL1, heteroclinic1s, heteroclinic2s], 'Halo orbit', '$\varphi(\mathbf{x}_A,t)$', '$\varphi(\mathbf{x}_B,t)$' ,'interpreter', 'latex');
    end
end

%}
