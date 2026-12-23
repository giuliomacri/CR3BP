%% Jacobi constant of the CR3BP plus Moon gravity field
function Cj = Jacobi_constant_Moon(mu, X)

% Persistent variables instead of globals for speed
persistent RM C S GFE_nxm 

% Check if the persistent variables are empty
if isempty(mu) || isempty(C) || isempty(S) || isempty(RM) || isempty(GFE_nxm)
    [~, RM, C, S, GFE_nxm, ~] = auxiliary_global_fun;
end

%global RM C S GFE_nxm

% Degree and order of gravity field expansion nxm
max_n = GFE_nxm(1);
if length(GFE_nxm) == 1
    max_m = max_n;
elseif length(GFE_nxm) == 2
    max_m = GFE_nxm(2);
end

[x_E, x_M, x_com] = body_position_CR3BP(mu);

x =  X(1);  y = X(2);  z = X(3);
vx = X(4); vy = X(5); vz = X(6);

rE = sqrt((x-x_E)^2 + y^2 + z^2);
rM = sqrt((x-x_M)^2 + y^2 + z^2);

% Initialize G_M
G_M = 0;

if max_n >= 2
    %% Add Moon geopotential
    % Normalized gravity coeff.

   
    sin_phi = z/rM;
    %cos_phi = sqrt(1-sin_phi^2);

    sin_l = y/sqrt(x^2+y^2);
    cos_l = x/sqrt(x^2+y^2);

    % Russel and Lara (A2)
    sin_ml(1) = 0;
    cos_ml(1) = 1;
    sin_ml(2) = sin_l;
    cos_ml(2) = cos_l;
    for m = 3:max_n+1
        sin_ml(m) = 2*cos_l * sin_ml(m-1) - sin_ml(m-2);
        cos_ml(m) = 2*cos_l * cos_ml(m-1) - cos_ml(m-2);
    end

    for n = 2: max_n

        % call custom Legendre functions, and recall that the m index must be shifted by +1 bc MATLAB starts from 1
        P_nm = legendre_Pnm(n, sin_phi);

        for m = 0: min(n, max_m)

            CS =  C(n+1,m+1)*cos_ml(m+1)  + S(n+1,m+1)*sin_ml(m+1);
            G_M = G_M + ( (mu/rM) * (RM/rM)^n * CS *  P_nm(m+1));

        end
    end
end


Cj = (x - x_com).^2 + y.^2 + ...
     2*(1-mu)./rE + ...
     2*mu./rM + ...
     2*G_M - ...
     (vx.^2 + vy.^2 + vz.^2);
