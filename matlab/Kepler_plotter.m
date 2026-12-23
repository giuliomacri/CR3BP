function [] = Kepler_plotter(X_family, X_Jacobi, X_period, m, title_str, title_str2)

global options

%% Colormap and more
max_range = length(X_period);
cmap = colormap('parula');
zmap = linspace( min(X_Jacobi(1:max_range)), max(X_Jacobi(1:max_range)), length(cmap));

if length(X_Jacobi) == 1
    zmap = linspace(min(X_Jacobi(1:max_range))-1e-2, max(X_Jacobi(1:max_range))+1e-2, length(cmap));
end
%% Orbit

X0 = X_family(m,:);
T = X_period(m);
tspan = [0 T];
[tt,yy]=ode89(@CR3BP_eom_Moon,tspan,X0,options);

 %% Jacobi color gradient
color = interp1( zmap, cmap, X_Jacobi(m));


%% Keplerian elements


a = zeros(length(yy),1); e_mag = a; incl = a; Omega = a; w_rad = a; nu = a; r_mag = a;

yy_in = 0*yy;
shift = 0;
for j = 1 : length(yy)
     
    
     [yy_in(j,1:3), yy_in(j,4:6)] = synodic2inertial(yy(j,1:3), yy(j,4:6), tt(j), shift);
     [a(j), e_mag(j), incl(j), Omega(j), w_rad(j), nu(j), r_mag(j)] = cart2kep(yy_in(j,:));

     if Omega(j) < 10*   pi/180
         Omega(j) = Omega(j) +2*pi;
     end
    
    %yy(j,4:6) = yy(j,4:6) + cross([0 0 1], yy(j,1:3));
    %yy(j,4:6) = yy(j,4:6) + cross([0 0 1], yy(j,1:3));
    %[a(j), e_mag(j), incl(j), Omega(j), w_rad(j), nu(j), r_mag(j)] = cart2kep(yy(j,:));
end


%% Conversions
% Convert inclination from rad to deg
incl = rad2deg(incl);

% Convert longitude of ascending node, argument of periapsis and true anomaly from rad to deg
Omega = rad2deg(Omega);
w = rad2deg(w_rad);

%nu = rad2deg(nu);

% Convert period from non-dimensional to days
tt = time_nd2day(tt);

% Convert SMA to km
EM_dist = 384400;
a = a * EM_dist;
r_mag = r_mag * EM_dist;


% Define the labels for the subplots
labels = {'$a \; [\mathrm{km}]$',...
        '$e$',...
        '$i \; [\mathrm{deg}]$',...
        '$\Omega \; [\mathrm{deg}]$',...;
        '$\omega \; [\mathrm{deg}]$',...;
        '$r \; [\mathrm{km}]$'};


%% Create subplot figure with aspect ratio of 4:1
figure(5)

tile = tiledlayout(6,1,'TileSpacing','tight','Padding','tight');

kmax = 6;

for k = 1:kmax

    ax = nexttile(k);

    % Plot the selected orbital element
    switch k
        case 1
            plot(tt, a,'-','color',color);
        case 2
            plot(tt, e_mag,'-','color',color);
        case 3
            plot(tt, incl,'-','color',color);
        case 4
            plot(tt, Omega,'-','color',color);
        case 5
            plot(tt, w,'-','color',color);
        case 6
            plot(tt, r_mag,'-','color',color);
    end

    ylabel(labels{k},'interpreter', 'latex');

    % Set x-axis limits
    xlim([min(tt), max(tt)])

    % Set y-axis label and y-axis tick label for leftmost tile
    if k < kmax
        set(ax,'XTickLabel',[]);
    end

    if k == 1     
        title(ax,title_str,'interpreter', 'latex')
    end

    if k == 1 || k == 6
        ax.YAxis.TickLabelFormat = '%.2f';
    end


    if k == 6
        xlabel(ax,'$t \; \; [\mathrm{days}] $','interpreter', 'latex');

        newticks = sort(unique([xticks, tt(end)]));
        xticks(newticks)
        ax.YAxis.TickLabelFormat = '%.2g';
    end


    box off

end


% Add Jacobi colorbar
if length(X_Jacobi) > 1
    clim([min(X_Jacobi(1:max_range)), max(X_Jacobi(1:max_range))])
else
    clim([min(X_Jacobi(1:max_range))-1e-2, max(X_Jacobi(1:max_range))+1e-2])
end
cb = colorbar;
cb.Layout.Tile = 'east';
ylabel(cb,'Jacobi constant', 'interpreter','latex')


% Set font size
match_LaTeX_fonts(gcf)


%% Eccentricity vec
figure(6)

plot(e_mag.*cos(w_rad), e_mag.*sin(w_rad),'-','color',color);

% Add Jacobi colorbar
if length(X_Jacobi) > 1
    clim([min(X_Jacobi(1:max_range)), max(X_Jacobi(1:max_range))])
else
    clim([min(X_Jacobi(1:max_range))-1e-2, max(X_Jacobi(1:max_range))+1e-2])
end
cb = colorbar;
ylabel(cb,'Jacobi constant', 'interpreter','latex')

title(title_str2,'interpreter', 'latex')

xlabel('$e  \cos \omega$','interpreter', 'latex');
ylabel('$e  \sin \omega$','interpreter', 'latex');
box off

% Set font size
match_LaTeX_fonts(gcf)
