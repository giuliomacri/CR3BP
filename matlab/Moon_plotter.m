%% Plot a spherical Moon at scale
function [] = Moon_plotter(mu, fig_id)

load_config;
data_folder = config.folder;
Rm = config.r2 / config.d;  % Moon radii in normalized units

if nargin < 2
    fig_id = 1;
end

figure(fig_id)
hold on

% Get Moon position
[~, x_M, ~] = body_position_CR3BP(mu);

% Create a sphere
[X,Y,Z] = sphere(50);

P2 = [x_M,0,0];
Xm = X * Rm + P2(1); Ym = Y * Rm + P2(2); Zm = Z * Rm + P2(3);

%% Moon
% Load the image of the moon

%!!! Matlab for some reason flips the texture map vertically, so that is
% manually flipped the Moon image o compensate, however Ganymede may or may not be flipped cos i don't remember

if strcmp(data_folder, 'MOON')  
    moon = imread('Moon_image/moon.jpeg');
elseif strcmp(data_folder, 'GANYMEDE')
    moon = imread('Moon_image/ganymede_cent.jpeg');
end


% Set the image as the texture of the surface plot
set(gcf, 'Renderer', 'opengl');
set(gca, 'NextPlot', 'add');

% Rotate the moon by 180 deg so that the earth faces the correct side of the Moon!
direction = [0 0 1]; % z-axis
rotate(surface(Xm,Ym,Zm, 'FaceColor', 'texturemap', 'CData', moon, 'EdgeColor', 'none'), direction, 180);

view([60 15])

daspect([1 1 1])
pbaspect([1 1 1])

xlabel('$x$','interpreter', 'latex');
ylabel('$y$','interpreter', 'latex');
zlabel('$z$','interpreter', 'latex');

%% set font size
match_LaTeX_fonts(gcf)

end
