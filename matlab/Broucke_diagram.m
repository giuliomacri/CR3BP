%% Broucke diagram
function Broucke_diagram(X_alpha_beta, X_Jacobi, max_range, title_str)

figure(3)

if length(max_range) == 2
    bad = max_range(2);
else
    bad = 0;
end
range = max_range(1) - bad;

%% Diagram lines
% see Zimovan or Bury (2022)
% see also Li, Tao, Jiang: Orbital Stability and Invariant Manifolds on Distant Retrograde Orbits around Ganymede and Nearby Higher-Period Orbits 
lim = 1e4;
x = linspace(-lim, lim, 1e5);
x_hopf = linspace(-4, 4);
x_2hopfa = linspace(-800, -4, 1e5);
x_2hopfb = linspace(4, 800, 1e5);

hold on
lw = 1;
tangent = plot(x,-2*x-2  , LineWidth= lw); %tangent
pdb = plot(x,2*x-2   , LineWidth= lw);  %period doubling
ptri = plot(x,x+1     , LineWidth= lw);    %period tripling
pquad = plot(x,x*0 + 2 , LineWidth= lw); %period quadrupling

pquint = plot(x, 1/(2*cos(4*pi/5))*x - (cos(8*pi/5) + 1)/cos(4*pi/5), 'k',  LineWidth= lw); %period quintupling
plot(x, 1/(2*cos(8*pi/5))*x - (cos(16*pi/5) + 1)/cos(8*pi/5), 'k', LineWidth= lw); %period quintupling

sec_hopf = plot(x_hopf , x_hopf .^2/4 + 2, LineWidth= lw); %secondary Hopf

plot(x_2hopfa , x_2hopfa .^2/4 + 2, LineWidth= lw, Color=[0.64, 0.08, 0.18]) %modified secondary Hopf
plot(x_2hopfb , x_2hopfb .^2/4 + 2, LineWidth= lw, Color=[0.64, 0.08, 0.18]) %modified secondary Hopf


%% Plot alpha and beta
colorbar
sz = 10;
scatter(X_alpha_beta(1:range,1),X_alpha_beta(1:range,2), sz, X_Jacobi(1:range)','filled')

cb = colorbar;
clim([min(X_Jacobi(1:max_range(1))) max(X_Jacobi(1:max_range(1)))])

xl = 1.1*max(abs(X_alpha_beta(1:range,1)));
yl = 1.1*max(abs(X_alpha_beta(1:range,2)));
xlim([-xl xl]);
ylim([-yl yl]); 


leg = legend([tangent, pdb, ptri, pquad, pquint, sec_hopf], 'Tangent','Period doubling','Period tripling','Period quadrupling',...
        'Period quintupling', 'Secondary Hopf', 'interpreter', 'latex');
legend_location = 'best';
set(leg, 'Location', legend_location);


title(title_str,'interpreter', 'latex')
%title('Broucke diagram','interpreter', 'latex')


xlabel('$\alpha$','interpreter', 'latex');
ylabel('$\beta$','interpreter', 'latex');
ylabel(cb,'Jacobi constant', 'interpreter','latex');

%% set font size
%set(findall(gcf,'-property','FontSize'),'FontSize',15)
match_LaTeX_fonts(gcf)
