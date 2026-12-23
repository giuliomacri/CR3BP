%% Plot ZVC curve and forbidden region (colored area) for the specified initial conditions
function [] = ZVC_plot(X0_C)

global mu

if length(X0_C) == 1
    C = X0_C;
else
    X0 = X0_C;
    C = Jacobi_constant(mu, X0);
end

%E = -0.5*C
E =  @(x,y)  - 0.5*(x.^2 + y.^2) - (1-mu)./sqrt((x+mu).^2+y.^2) - mu./sqrt((x-1+mu).^2+y.^2);
Cj = @(x,y) -2*E(x,y);


figure(1)
[X,Y]=meshgrid(-1.5:0.005:1.5);
z=Cj(X,Y);
hold on

% Grey map single color
map = ones(64,3)*0.9;
colormap(map)

contourf(X,Y,-z,-[C,C])


%title('Forbidden region for $E = V(L_1)$, $\mu = 0.012155099 $ ','interpreter', 'latex')
%print('zerovel1', '-depsc')
