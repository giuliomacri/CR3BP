function [] = stab_plotter_Moon(X_family, X_stab, X_Jacobi, max_range, log_scale, title_str)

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


X_stab = real(X_stab);

%%  nu 1,2,3
figure(2)

x = linspace(0, 180, 2);

hold on
plot(x, 0*x +1, 'k') 
%plot(x, 0*x -1, 'k') 

sz = 10;
scatter(incl(1:range,1), X_stab(1:range,1), sz, X_Jacobi(1:range)', 'filled'); %hold on
scatter(incl(1:range,1), X_stab(1:range,2), sz, X_Jacobi(1:range)', 'filled'); %hold on
scatter(incl(1:range,1), X_stab(1:range,3), sz, X_Jacobi(1:range)', 'filled'); %hold on


% Colorbar
cb = colorbar;
if length(X_Jacobi) > 1
    clim([min(X_Jacobi(1:max_range)), max(X_Jacobi(1:max_range))])
else
    clim([min(X_Jacobi(1:max_range)), max(X_Jacobi(1:max_range))*1.2])
end

% x axis limits
xa = min(incl(1:range,1));
xb = max(incl(1:range,1));
xlim([xa, xb])


%% Log scale
if log_scale == 1
    if exist('yscale_symlog', 'file') == 2  % optional helper from MATLAB File Exchange (see README)
        yscale_symlog()
    end
end

title(title_str,'interpreter', 'latex')

xlabel('$i \; [\mathrm{deg}]$','interpreter', 'latex');
ylabel('$\nu_i$','interpreter', 'latex');
ylabel(cb,'Jacobi constant', 'interpreter','latex');

%% Set font size
match_LaTeX_fonts(gcf)


% Old version


%xyz = 6; % 6: vz0
%scatter(X_family(1:range,xyz), X_stab(1:range,1), sz, X_Jacobi(1:range)', 'filled'); %hold on
%scatter(X_family(1:range,xyz), X_stab(1:range,2), sz, X_Jacobi(1:range)', 'filled'); 
%scatter(X_family(1:range,xyz), X_stab(1:range,3), sz, X_Jacobi(1:range)', 'filled');
