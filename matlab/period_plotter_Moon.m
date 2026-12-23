function [] = period_plotter_Moon(X_family, X_Jacobi, X_period, max_range, title_str)

if length(max_range) == 2
    bad = max_range(2);
else
    bad = 0;
end
range = max_range(1) - bad;


%% Keplerian elements
a = zeros(range,1); e_mag = a; incl = a; omega = a; theta = a; nu = a;
for j = 1 : range
    [a(j), e_mag(j), incl(j), omega(j), theta(j), nu(j)] = cart2kep(X_family(j,:));
end

%% Conversions
% Convert inclination from rad to deg
incl = rad2deg(incl);

% Convert period from non-dimensional to days
X_period = time_nd2day(X_period);


%% Inclination of RGT family
figure(4)
hold on
sz = 10;


scatter(incl(1:range,1), X_period(1:range), sz, X_Jacobi(1:range)', 'filled'); %hold on

% Colorbar
cb = colorbar;
clim([min(X_Jacobi(1:max_range(1))) max(X_Jacobi(1:max_range(1)))])


% x axis limits
xa = min(incl(1:range,1));
xb = max(incl(1:range,1));
xlim([xa, xb])

ya = min(X_period(1:range));
yb = max(X_period(1:range));


title(title_str,'interpreter', 'latex')


xlabel('$i \; [\mathrm{deg}]$','interpreter', 'latex');
ylabel('$T \; [\mathrm{days}]$','interpreter', 'latex');
ylabel(cb,'Jacobi constant', 'interpreter','latex');

% Set font size
match_LaTeX_fonts(gcf)
