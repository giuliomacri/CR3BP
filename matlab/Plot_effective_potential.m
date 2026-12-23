%% Plot of the effective potential U^*

%clear all;
%close all; 
%clf;

mu = 0.0121505856; %Earth-Moon

[x,y] = meshgrid(-5:0.02:5); 

U = 0.5*(x.^2 + y.^2) + (1-mu)./sqrt((x+mu).^2+y.^2) + mu./sqrt((x-1+mu).^2+y.^2);

%figure
hold on
lagrangian_plotter(mu,0.1)

shift = -1.45;
surf(x,y,U+shift, 'FaceColor','flat')
set(gca,'zdir','reverse');
%shading flat

A = 1.1*[-1 1.2 -1 1];
axis([A  0  1.1 ])
view([0 90])
view([-24 32])

clim([0 1.4]);
colormap(flipud(colormap))
%colorbar
xlabel('$x$','interpreter', 'latex');
ylabel('$y$','interpreter', 'latex');
zlabel('$\mathcal{U}^*$','interpreter', 'latex')

h = gca; % get the current axes handle
z_ticks = get(h, 'ZTick'); % get the current ZTick values
constant_value = shift; % specify the constant value
new_z_tick_labels = cellfun(@num2str, num2cell(z_ticks - constant_value), 'UniformOutput', false); % scale the ZTick values by the constant value and convert to strings
set(h, 'ZTickLabel', new_z_tick_labels); % set the new ZTickLabel values


%title('Effective potential $\mathcal{U}^*$ for the Earth-Moon system on the $xy$ plane','interpreter', 'latex')

%% set font size
set(findall(gcf,'-property','FontSize'),'FontSize',15)

%print('effective_potential', '-depsc')
