%% Plot ZVL curves and forbidden regions (colored area) 

clear all
close all;

global mu

load_config;
data_folder = config.folder;
mu = config.mu;


%% Choose cut planes: 1 or 2 (see later)
plane = 1;

%% Functions
%F = -2U^* = Cj
F =  @(x,y)  (x.^2 + y.^2) + 2*(1-mu)./sqrt((x+mu).^2+y.^2) + 2*mu./sqrt((x-1+mu).^2+y.^2);

%dU^*/dx
f = @(x) -x + (1-mu)*(x+mu)/(norm(x+mu))^3 + (mu)*(x-1+mu)/(norm(x-1+mu))^3;


%E = -0.5*C
E3D =  @(x,y,z)  - 0.5*(x.^2 + y.^2) - (1-mu)./sqrt((x+mu).^2+y.^2+z.^2) - mu./sqrt((x-1+mu).^2+y.^2+z.^2);
Cj3D = @(x,y,z) -2*E3D(x,y,z);


%% Lagrangian points
L1 = [fzero(f,0.85),0,0];  %check this values if you change \mu
L2 = [fzero(f,1.15),0,0];
L3 = [fzero(f,-1),  0,0];
L4 = [0.5 - mu,   0.5*sqrt(3),0];
L5 = [0.5 - mu, - 0.5*sqrt(3),0];

P1 = [-mu,0,0];
P2 = [1-mu,0,0];

C1 = F(L1(1),L1(2)); 
C2 = F(L2(1),L2(2)); 
C3 = F(L3(1),L3(2)); 
C4 = F(L4(1),L4(2)) + 0.0005;
C5 = F(L5(1),L5(2)) + 0.0005;

Cjmin = 2.8;
Cjmax = 5.6;
Cint = Cjmin: .5 :Cjmax;
Cvec = [Cint, C1, C2, C3, C5];


%% ZVS 
figure(1)
hold on


if plane == 1
    %% Cut through xz plane and z = \pm 1 planes
    h = 0.01;
    a = -1.5;  b = 1.5;
    [X,~,~]=meshgrid(a : h : b);
    [~,~,Z]=meshgrid(a/2 : h/2 : b/2);
    [~,Y,~]=meshgrid(0 : h : 2*b);
    ZVS = Cj3D(X,Y,Z);

    xlim([a,b]); ylim([0,2]); zlim([-0.75,0.75]);
elseif plane == 2
    %% Cut through xy plane 
    h = 0.01;
    a = -2.5;  b = 2.5;
    [X,~,~]=meshgrid(a : h : b);
    [~,~,Y]=meshgrid(a : h : b);
    [~,Z,~]=meshgrid(-b/(5/2) : h/2/(5/2) : 0);
    ZVS = Cj3D(X,Y,Z);
    
    xlim([-2,2]); ylim([-2,2]); zlim([-.625,0.1]);
    view([100 50])

end

%% Color stuff
clim([Cjmin,Cjmax]);
clim('manual')

cmap = colormap;

%Create Colorbar
cb = colorbar ; 
ylabel(cb,'Jacobi constant', 'interpreter','latex');


for C = Cvec
color_idx = floor((size(cmap,1)-1)*(C-Cjmin)/(Cjmax-Cjmin))+1;
color = cmap(color_idx,:);

surf = patch(isosurface(X, Y, Z, ZVS, C));
set(surf, 'FaceColor', color, 'EdgeColor', 'none', 'FaceAlpha', .8)
end

%Lighting
camlight


% Lagrange points plot 
if plane == 1
    n = 123.1;
elseif plane == 2
    n = 12345.1;
end

lagrangian_plotter(mu,n) %123.1 is for red markers
axis equal

match_LaTeX_fonts(gcf)
