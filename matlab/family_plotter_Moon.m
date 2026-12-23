function family_plotter_Moon(X_family, X_Jacobi, X_period, plot_range, ghost, bif)

global options

if nargin < 6
    bif = [];
    if nargin < 5
        ghost = 0;
    end
end

%% Plot orbits
figure(1)

%% Colormap and more
max_range = length(X_period);
cmap = colormap('parula');
zmap = linspace( min(X_Jacobi(1:max_range)), max(X_Jacobi(1:max_range)), length(cmap));

if length(X_Jacobi) == 1
    zmap = linspace(min(X_Jacobi(1:max_range))-1e-2, max(X_Jacobi(1:max_range))+1e-2, length(cmap));
end

for m = plot_range   % selected orbits

    X0 = X_family(m,:);

    %% EOM solve updated
    T = X_period(m);
    tspan = [0 T];
    [~,yy]=ode89(@CR3BP_eom_Moon,tspan,X0,options);

    
    %% Jacobi color gradient
    color = interp1( zmap, cmap, X_Jacobi(m));

    plot3(yy(:,1),yy(:,2),yy(:,3),'-','color',color); hold on

end

% Add Jacobi colorbar
if length(X_Jacobi) > 1
    clim([min(X_Jacobi(1:max_range)), max(X_Jacobi(1:max_range))])
else
    clim([min(X_Jacobi(1:max_range))-1e-2, max(X_Jacobi(1:max_range))+1e-2])
end

cb = colorbar;

daspect([1 1 1])
pbaspect([1 1 1])

%% Ghost plot
if ghost == 1


    xl = xlim;
    yl = ylim;
    zl = zlim;

    axis([xl yl zl]);

    if L == 1 || L == 3
        a = xl(1); b = yl(2); c = zl(1);
    elseif L == 2
        a = xl(2); b = yl(2); c = zl(1);
    end


    for m = plot_range      % selected orbits

        X0 = X_family(m,:);

        %% EOM solve updated
        T = X_period(m);
        tspan = [0 T];
        [~,yy]=ode89(@CR3BP_eom_Moon,tspan,X0,options);


        plot3(yy(:,1),yy(:,2),0*yy(:,3) + c,'-','color',[.5 .5 .5]);
        plot3(yy(:,1),0*yy(:,2) + b ,yy(:,3),'-','color',[.5 .5 .5]);
        plot3(0*yy(:,1) + a ,yy(:,2),yy(:,3),'-','color',[.5 .5 .5]);


    end
end

if bif ~= 0
    for k = bif
        X0 = X_family(k,:);
        T = X_period(k);
        tspan = [0 T];
        [~,yy]=ode89(@CR3BP_eom_Moon,tspan,X0,options);
        plot3(yy(:,1),yy(:,2),yy(:,3),'-','color','k','LineWidth',2); hold on
    end
end

%% Final settings

xlabel('$x$','interpreter', 'latex');
ylabel('$y$','interpreter', 'latex');
zlabel('$z$','interpreter', 'latex');
ylabel(cb,'Jacobi constant', 'interpreter','latex');

%% set font size
match_LaTeX_fonts(gcf)
