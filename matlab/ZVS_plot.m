%% Plot ZVS curve and forbidden region (colored area) for the specified initial conditions
function [] = ZVS_plot(X0_C)

global mu

if length(X0_C) == 1
    C = X0_C;
else
    X0 = X0_C;
    C = Jacobi_constant(mu, X0);
end


%E = -0.5*C
E3D =  @(x,y,z)  - 0.5*(x.^2 + y.^2) - (1-mu)./sqrt((x+mu).^2+y.^2+z.^2) - mu./sqrt((x-1+mu).^2+y.^2+z.^2);
Cj3D = @(x,y,z) -2*E3D(x,y,z);


% Plot the zero velocity surface using the isosurface function
%% Cut through xz plane and z = \pm 1 planes
h = 0.01;
a = -1.5;  b = 1.5;
[X,~,~]=meshgrid(a : h : b);
[~,~,Z]=meshgrid(a/2 : h/2 : b/2);
[~,Y,~]=meshgrid(0 : h : 2*b);
ZVS = Cj3D(X,Y,Z);

figure(1)
surf = patch(isosurface(X, Y, Z, ZVS, C));
set(surf, 'FaceColor', .85*[1,1,1], 'EdgeColor', 'none', 'FaceAlpha', .4)

camlight
