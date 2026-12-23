%% Jacobi constant (Eq. 14.71)
function Cj = Jacobi_constant(mu, X0)


F_Cj = @(x,y,z,vx,vy,vz) (x.^2 + y.^2) + ...
    2*(1-mu)./sqrt((x+mu).^2+y.^2 + z.^2) + ...
    2*mu./sqrt((x-1+mu).^2+y.^2 + z.^2) - (vx.^2 + vy.^2 + vz.^2);

Cj = F_Cj(X0(1), X0(2), X0(3), X0(4), X0(5), X0(6));
