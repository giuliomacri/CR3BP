%% Plot ZVL curves and forbidden regions (colored area) 

clear all
close all;

global mu
mu = 0.0121505856; %Earth-Moon

%% Choose plane: 
% 1: xy
% 2: xz
% 3: yz

plane = 3;


%% Functions
%F = -2V = Cj
F =  @(x,y)  (x.^2 + y.^2) + 2*(1-mu)./sqrt((x+mu).^2+y.^2) + 2*mu./sqrt((x-1+mu).^2+y.^2);

%dV/dx
f = @(x) -x + (1-mu)*(x+mu)/(norm(x+mu))^3 + (mu)*(x-1+mu)/(norm(x-1+mu))^3;


%% Lagrangian points
L1 = [fzero(f,0.85),0,0];  %check this values if you change \mu
L2 = [fzero(f,1.15),0,0];
L3 = [fzero(f,-1),  0,0];
L4 = [0.5 - mu,   0.5*sqrt(3),0];
L5 = [0.5 - mu, - 0.5*sqrt(3),0];

P1 = [-mu,0,0];
P2 = [1-mu,0,0];

C1 = F(L1(1),L1(2)); %- 0.0015;
C2 = F(L2(1),L2(2)); %- 0.0015;
C3 = F(L3(1),L3(2)); %- 0.0015;
C4 = F(L4(1),L4(2)) + 0.0005;
C5 = F(L5(1),L5(2)) + 0.0005;

Cjmin = 2.8;
Cjmax = 5.6;
Cint = Cjmin: .2 :Cjmax;

%Set for which values of the Jacobi constant to show the ZVC
Cvec = sort([Cint, 3.1, C1, C2, C3, C5]);


%% Functions for each plane 
% 1: xy plane
E =  @(x,y)  - 0.5*(x.^2 + y.^2) - (1-mu)./sqrt((x+mu).^2+y.^2) - mu./sqrt((x-1+mu).^2+y.^2);
Cj = @(x,y) -2*E(x,y);

% 2: xz plane
Exz = @(x,z)  - 0.5*(x.^2 ) - (1-mu)./sqrt((x+mu).^2+z.^2) - mu./sqrt((x-1+mu).^2+z.^2);
Cjxz = @(x,z) -2*Exz(x,z);

% 3: yz plane
Eyz = @(y,z)  - 0.5*(y.^2 ) - (1-mu)./sqrt(y.^2+z.^2) - mu./sqrt(y.^2+z.^2);
Cjyz = @(y,z) -2*Eyz(y,z);


%% ZVC on xy plane
figure(1)
hold on

[X,Y]=meshgrid(-1.5:0.005:1.5);


if plane == 1
    % For xy plane
    zvc=Cj(X,Y);
elseif plane == 2
    % For xz plane
    zvc=Cjxz(X,Y);
elseif plane == 3
    % For yz plane
    zvc=Cjyz(X,Y);
end
  
%% Contours of ZVC
%contourf(X,Y,-z,-[C,C]);
contourf(X,Y,-zvc,-Cvec);

%% Color stuff


clim([-Cjmax,-Cjmin]);
clim('manual')

cb = colorbar ; %Create Colorbar
cb.Ticks = linspace(-Cjmax, -Cjmin, 11) ; %Create 10 ticks 
cb.TickLabels = num2cell(Cjmax: -(Cjmax-Cjmin)/10 : Cjmin) ; %Replace the labels 
ylabel(cb,'Jacobi constant', 'interpreter','latex');

%reverse colorbar
cmap = colormap(flipud(parula));
set(cb,'YDir','reverse');

% Correct axis labels
if plane == 1
    % Plot Lagrangian Points
    lagrangian_plotter(mu,0)
elseif plane == 2
    % Plot Lagrangian Points
    lagrangian_plotter(mu,123)
elseif plane == 3
    daspect([1 1 1])
    pbaspect([1 1 1])
    xlabel('$y$','interpreter', 'latex');
    ylabel('$z$','interpreter', 'latex');
end

match_LaTeX_fonts(gcf)

%title([' $C = ', num2str(round(C,2)), '$'], 'Interpreter', 'latex');
