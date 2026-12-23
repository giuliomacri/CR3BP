% Find state transition matrix \phi at time tf
function [Xtf, Phi] = STM_Moon(tf, X0)

% Persistent variables instead of globals for speed
persistent mu RM C S GFE_nxm options

% Check if the persistent variables are empty
if isempty(mu) || isempty(C) || isempty(S) || isempty(RM) || isempty(GFE_nxm)
    [mu, RM, C, S, GFE_nxm, options] = auxiliary_global_fun;
end

%global mu RM C S GFE_nxm options

% Degree and order of gravity field expansion nxm
max_n = GFE_nxm(1);
if length(GFE_nxm) == 1
    max_m = max_n;
elseif length(GFE_nxm) == 2
    max_m = GFE_nxm(2);
end

[x_E, x_M, x_com] = body_position_CR3BP(mu);

tspan = [0 tf];
I6 = eye(6); I6_1D = reshape(I6,1,[]);

X0_phi0 = [X0, I6_1D];

[~,x_phi]=ode89(@rhs_x_phi,tspan,X0_phi0,options);
Phi = reshape(x_phi(end,7:end),[6,6]);
Xtf = x_phi(end,1:6);


    % RHS
    function rhs_x_phi = rhs_x_phi(~, X_phi)

        X = X_phi(1:6);
        Phi = X_phi(7:end);

        % Initialize
        f = zeros(length(X),1);
        d2G_cart = zeros(3,3);
        dG_r = 0; dG_phi = 0; dG_lam = 0;
        d2G_r2 = 0; d2G_rphi = 0; d2G_rlam = 0; 
        d2G_phi2 = 0;d2G_philam = 0; d2G_lam2 = 0;

        x =  X(1);  y = X(2);  z = X(3);
        vx = X(4); vy = X(5); vz = X(6);

        
        %% C3BP potential: Eq. 14.61, 14.62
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

        %% d2U/dr2
        Uxx = 1 - (1-mu)/rE^3 - mu/r^3 + 3*(1-mu)*(x - x_E)^2/rE^5 + 3*mu*(x-x_M)^2/r^5;
        Uyy = 1 - (1-mu)/rE^3 - mu/r^3 + 3*((1-mu)/rE^5 + mu/r^5)*y^2;
        Uzz =   - (1-mu)/rE^3 - mu/r^3 + 3*((1-mu)/rE^5 + mu/r^5)*z^2;
        Uxy = 3*( (1-mu)*(x-x_E)/rE^5 + mu*(x-x_M)/r^5 )*y;
        Uxz = 3*( (1-mu)*(x-x_E)/rE^5 + mu*(x-x_M)/r^5 )*z;
        Uyz = 3*( (1-mu)/rE^5 + mu/r^5 )*y*z;

        if max_n >= 2
        
        %% Partials of the spherical coordinates
        % Calculate the partial derivatives of r
        dr(1) = x/r;  dr(2) = y/r;  dr(3) = z/r;

        % Calculate the partial derivatives of phi
        dphi(1) = -x * z / (r^2 * sqrt(x^2 + y^2));
        dphi(2) = -y * z / (r^2 * sqrt(x^2 + y^2));
        dphi(3) = (1 - z^2 / r^2) / sqrt(x^2 + y^2);
        
        % Calculate the partial derivatives of lambda
        dlam(1) = -y / (x^2 + y^2);
        dlam(2) =  x / (x^2 + y^2);
        dlam(3) = 0;

        % Calculate the second-order partial derivatives of r
        d2r(1,1) = (y^2 + z^2) / r^3;
        d2r(2,2) = (x^2 + z^2) / r^3;
        d2r(3,3) = (x^2 + y^2) / r^3;
        d2r(1,2) = -x * y / r^3;
        d2r(1,3) = -x * z / r^3;      
        d2r(2,3) = -y * z / r^3;
        
        % Calculate the second-order partial derivatives of phi
        d2phi(1,1) = z*(2*x^4 + x^2*y^2 - y^2*(y^2+z^2)) / ((x^2+y^2)^(3/2) * r^4);
        d2phi(1,2) = x*y*z*(3*x^2 + 3*y^2 + z^2)         / ((x^2+y^2)^(3/2) * r^4);
        d2phi(1,3) = -x*(x^2+y^2-z^2)                    / (sqrt(x^2+y^2)   * r^4);
        d2phi(2,2) = -z*(x^4 + x^2*(z^2-y^2) - 2*y^4)    / ((x^2+y^2)^(3/2) * r^4);
        d2phi(2,3) = -y*(x^2+y^2-z^2)                    / (sqrt(x^2+y^2)   * r^4);
        d2phi(3,3) = -2*z*sqrt(x^2+y^2)                  / r^4;
        
        % Calculate the second-order partial derivatives of lambda
        d2lam(1,1) = 2*x*y     / (x^2+y^2)^2;
        d2lam(1,2) = (y^2-x^2) / (x^2+y^2)^2;
        d2lam(1,3) = 0;
        d2lam(2,2) = -2*x*y    / (x^2+y^2)^2;
        d2lam(2,3) = 0;
        d2lam(3,3) = 0;
       
        %% Add Moon geopotential
        % Normalized gravity coeff.
    
        sin_phi = z/r;
        cos_phi = sqrt(1-sin_phi^2);
    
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


        %% Derivative of the nonspherical potential G
        for n = 2: max_n

        % call custom Legendre functions, and recall that the m index must be shifted by +1 bc MATLAB starts from 1
        [P_nm, dP_nm, d2P_nm] = legendre_Pnm(n, sin_phi);
        
            for m = 0: min(n, max_m)
    
                CS = C(n+1,m+1)*cos_ml(m+1) + S(n+1,m+1)*sin_ml(m+1);
                SC = S(n+1,m+1)*cos_ml(m+1) - C(n+1,m+1)*sin_ml(m+1);
                
    
                % dG_sph
                dG_r =    dG_r -mu/r^2   * (n+1) * (RM/r)^n * CS *  P_nm(m+1);
                dG_phi =  dG_phi +mu/r   *         (RM/r)^n * CS * dP_nm(m+1);
                dG_lam =  dG_lam +mu/r   *   m  *  (RM/r)^n * SC *  P_nm(m+1);
    
                % d2G_sph
                d2G_r2 =    d2G_r2    + mu/r^3 * (n+1)*(n+2)  * (RM/r)^n * CS *     P_nm(m+1);
                d2G_rphi =  d2G_rphi  - mu/r^2 * (n+1)        * (RM/r)^n * CS *    dP_nm(m+1);
                d2G_rlam =  d2G_rlam  - mu/r^2 * (n+1)* m     * (RM/r)^n * SC *     P_nm(m+1);
    
                d2G_phi2 =    d2G_phi2    + mu/r  *       (RM/r)^n * CS *    d2P_nm(m+1);
                d2G_philam =  d2G_philam  + mu/r  * m   * (RM/r)^n * SC *     dP_nm(m+1);
                d2G_lam2 =    d2G_lam2    - mu/r  * m^2 * (RM/r)^n * CS *      P_nm(m+1);
    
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
            
        
        %% Convert to Cartesian using chain rule: d2G/dr2 

        for alpha = 1:3
            for beta = 1 : alpha %recall its symmetric!
                 d2G_cart(alpha,beta) = d2G_r2     * dr(alpha) * dr(beta) + ...
                                        d2G_rphi   * dr(alpha) * dphi(beta) + ...
                                        d2G_rlam   * dr(alpha) * dlam(beta) + ...
                                        d2G_rphi   * dphi(alpha) * dr(beta) + ...
                                        d2G_phi2   * dphi(alpha) * dphi(beta) + ...
                                        d2G_philam * dphi(alpha) * dlam(beta) + ...
                                        d2G_rlam   * dlam(alpha) * dr(beta) + ...
                                        d2G_philam * dlam(alpha) * dphi(beta) + ...
                                        d2G_lam2   * dlam(alpha) * dlam(beta) + ...
                                        dG_r       * d2r(alpha,beta) + ...
                                        dG_phi     * d2phi(alpha,beta) + ...
                                        dG_lam     * d2lam(alpha,beta);
            end
        end

        end

        %% Add to the CR3BP potential: d2U*/dr2
        Uxx = Uxx + d2G_cart(1,1);
        Uxy = Uxy + d2G_cart(1,2);
        Uxz = Uxz + d2G_cart(1,3);
        Uyy = Uyy + d2G_cart(2,2);
        Uyz = Uyz + d2G_cart(2,3);
        Uzz = Uzz + d2G_cart(3,3);
        

        % Assemble
        I3= eye(3);
        Zero = zeros(3);
        Omega = [0 2 0; -2 0 0; 0 0 0];
        G = [Uxx Uxy Uxz; Uxy Uyy Uyz; Uxz Uyz Uzz];
 
        A = [Zero, I3; G, Omega];

        Phi = reshape(Phi,[6,6]);
        rhs_phi = A*Phi;
        rhs_phi = reshape(rhs_phi,[36,1]);
        rhs_x = f;
        rhs_x_phi = [rhs_x; rhs_phi];

    end

end
