function [] = period_plotter(X_family, X_period, X_Jacobi, max_range, title_str)

if length(max_range) == 2
    bad = max_range(2);
else
    bad = 0;
end
range = max_range(1) - bad;

load_config;

% Convert period from non-dimensional to days
ctd = 1;
if ctd == 1
    T_EM = config.period  /3600/24; %days
    X_period = time_nd2day(X_period);
end


figure(4)

lim = -10;
x = linspace(-lim, lim, 2);

hold on


sz = 10;
scatter(X_family(1:range,1), X_period(1:range,1), sz, X_Jacobi(1:range)', 'filled'); 

% Colorbar
cb = colorbar;
clim([min(X_Jacobi(1:max_range(1))) max(X_Jacobi(1:max_range(1)))])


% x axis limits
xa = min(X_family(1:range,1));
xb = max(X_family(1:range,1));
xlim([xa, xb])

ya = min(X_period(1:range,1));
yb = max(X_period(1:range,1));


%% Plot y-lines for resonances within range of X_period
%i.e. p:q means that p*T = q*(2pi) (see Wikipedia definition)
% Build ratios with p <= 9, q <= 3
max_p = 9; max_q = 4;
ratios = [];
for p = 1:max_p
    for q = 1:max_q
        if gcd(p,q) == 1 % only consider coprime pairs
            ratios = [ratios; p q];
        end
    end
end

for i = 1:length(ratios)
    if ctd == 1
        y = T_EM/ratios(i,1)*ratios(i,2);
    elseif ctd == 0
        y = 2*pi/ratios(i,1)*ratios(i,2);
    end
    if y >= ya && y <= yb
        label = sprintf('$%d:%d$', ratios(i,1), ratios(i,2)); % create the label using LaTeX syntax
        plot(x, 0*x+y, 'k--', 'LineWidth', 1)
        text(xa + (xb-xa)*.2, y + (yb-ya)*.03, label, 'interpreter', 'latex',...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle')
    end
end

title(title_str,'interpreter', 'latex')
%title('Periods','interpreter', 'latex')

xlabel('$x_0$','interpreter', 'latex');
if ctd == 1
    ylabel('$T \; [\mathrm{days}]$','interpreter', 'latex');
elseif ctd == 0
    ylabel('$T$','interpreter', 'latex');
end
ylabel(cb,'Jacobi constant', 'interpreter','latex');

%% Set font size
match_LaTeX_fonts(gcf)
