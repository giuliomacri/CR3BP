%% Equations of motion in the CR3BP rotating frame, Moon centered with nonspherical Moon gravity field
function f = CR3BP_eom_Moon(~, X)

% Persistent variables instead of globals for speed
persistent mu RM C S GFE_nxm 

% Check if the persistent variables are empty
if isempty(mu) || isempty(C) || isempty(S) || isempty(RM) || isempty(GFE_nxm)
    [mu, RM, C, S, GFE_nxm, ~] = auxiliary_global_fun;
end

%global mu RM C S GFE_nxm options

% Degree and order of gravity field expansion nxm
max_n = GFE_nxm(1);
if length(GFE_nxm) == 1
    max_m = max_n;
elseif length(GFE_nxm) == 2
    max_m = GFE_nxm(2);
end

f = zeros(length(X),1);

dG_r = 0; dG_phi = 0; dG_lam = 0;

x =  X(1);  y = X(2);  z = X(3);
vx = X(4); vy = X(5); vz = X(6);

[x_E, x_M, x_com] = body_position_CR3BP(mu);

%% Eq. 14.61, 14.62

rE = sqrt((x-x_E)^2 + y^2 + z^2);
r = sqrt((x-x_M)^2 + y^2 + z^2);

Ux = (x - x_com) - (1-mu)*(x - x_E)/rE^3 - mu*(x - x_M)/r^3;
Uy =      y      - (1-mu)*y/rE^3 - mu*y/r^3;
Uz =             - (1-mu)*z/rE^3 - mu*z/r^3;

f(1) = vx;
f(2) = vy;
f(3) = vz;

f(4) =   2*vy + Ux;
f(5) = - 2*vx + Uy;
f(6) =          Uz;


if max_n >= 2
    %% Add Moon geopotential
    % Normalized gravity coeff.

    sin_phi = z/r;
    cos_phi = sqrt(1-sin_phi^2);

    sin_l = y/sqrt(x^2+y^2);
    cos_l = x/sqrt(x^2+y^2);

    % Russel and Lara (A2)
    sin_ml = zeros(max_n+1, 1);
    cos_ml = zeros(max_n+1, 1);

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
        [P_nm, dP_nm, ~] = legendre_Pnm(n, sin_phi);
        

        for m = 0: min(n, max_m)

            CS = C(n+1,m+1)*cos_ml(m+1) + S(n+1,m+1)*sin_ml(m+1);
            SC = S(n+1,m+1)*cos_ml(m+1) - C(n+1,m+1)*sin_ml(m+1);

            % dG_sph
            dG_r =    dG_r   - mu/r^2 * (n+1) * (RM/r)^n * CS *     P_nm(m+1);
            dG_phi =  dG_phi + mu/r   *         (RM/r)^n * CS *    dP_nm(m+1);
            dG_lam =  dG_lam + mu/r   *   m  *  (RM/r)^n * SC *  P_nm(m+1);
        end
    end

    % Convert (\nabla G_M) from spherical to inertial coordinates as in Russel and Lara (lambda and phi are swapped in order)
    rot_mat = [cos_phi*cos_l, -sin_phi*cos_l, -sin_l;
               cos_phi*sin_l, -sin_phi*sin_l,  cos_l;
               sin_phi      ,  cos_phi      ,     0];


    % Take into account Polar singularity as described in Read et al. (2015) "STM for perturbed... "
    polar_tol = 1e-16;
    if abs(cos_phi)  > polar_tol
        dG_cart = rot_mat * [dG_r; dG_phi/r; dG_lam/(r*cos_phi)];
    else
        dG_cart = rot_mat * [dG_r; 0; 0];
    end


    % Add (\nabla G_M) to rhs
    f(4) =  f(4) + dG_cart(1);
    f(5) =  f(5) + dG_cart(2);
    f(6) =  f(6) + dG_cart(3);

end

end
