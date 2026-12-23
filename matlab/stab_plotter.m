function [] = stab_plotter(X_family, X_stab, X_Jacobi, max_range, log_scale, title_str)

if length(max_range) == 2
    bad = max_range(2);
else
    bad = 0;
end
range = max_range(1) - bad;


X_stab = real(X_stab);

%%  nu 1,2,3
figure(2)

lim = -10;
x = linspace(-lim, lim, 2);

hold on
plot(x, 0*x +1, 'k') 
plot(x, 0*x -1, 'k') 


sz = 10;
scatter(X_family(1:range,1), X_stab(1:range,1), sz, X_Jacobi(1:range)', 'filled'); %hold on
scatter(X_family(1:range,1), X_stab(1:range,2), sz, X_Jacobi(1:range)', 'filled'); 
scatter(X_family(1:range,1), X_stab(1:range,3), sz, X_Jacobi(1:range)', 'filled');

% Colorbar
cb = colorbar;
clim([min(X_Jacobi(1:max_range(1))) max(X_Jacobi(1:max_range(1)))])


% x axis limits
xa = min(X_family(1:range,1));
xb = max(X_family(1:range,1));
xlim([xa, xb])


%% Log scale
if log_scale == 1
    if exist('yscale_symlog', 'file') == 2  % optional helper from MATLAB File Exchange (see README)
        yscale_symlog()
    end
end

%legend('$\nu_1$','interpreter', 'latex'); 
%text(X_family(max_range,1),real(X_stab(max_range,1)),'$L_4/L_5$ Planar','interpreter', 'latex')
%title('Stability indices','interpreter', 'latex')

title(title_str,'interpreter', 'latex')

xlabel('$x_0$','interpreter', 'latex');
ylabel('$\nu_i$','interpreter', 'latex');
ylabel(cb,'Jacobi constant', 'interpreter','latex');

%% Set font size
match_LaTeX_fonts(gcf)
