%% Compute the normalized Legendre associated function of degree n and order m at x = \sin\phi
%care the indices are shifted by +1 bc MATLAB indices starts from 1 not 0!

function [P_nm, dP_nm, d2P_nm] = legendre_Pnm(n, x)

%global GFE_nxm 

persistent alpha_nm_matrix GFE_nxm

% Check if the persistent variables are empty
if isempty(GFE_nxm)
    [~, ~, ~, ~, GFE_nxm, ~] = auxiliary_global_fun;
    if isempty(GFE_nxm)
        GFE_nxm = n;
    end
end

% Preallocate normalization factors
if isempty(alpha_nm_matrix) % Initialize the matrix if it doesn't exist yet
    max_n = GFE_nxm(1);
    if length(GFE_nxm) == 1
        max_m = max_n;
    elseif length(GFE_nxm) == 2
        max_m = GFE_nxm(2);
    end

    alpha_nm_matrix = NaN(max_n+3, max_m+3); % +3 to account for index shift and derivatives

    % Compute all possible alpha_nm in advance
    for n = 0:max_n
        for m = 0:n
            if m == 0
                deltam0 = 1;
            else
                deltam0 = 0;
            end
            alpha_nm_matrix(n+1, m+1) = sqrt( factorial(n+m)/ ( (2-deltam0)*(2*n+1)*factorial(n-m) ) );
        end
    end
end

% Trigonometric expressions
sinphi = x;
cosphi = sqrt(1 - sinphi^2);
tanphi = sinphi / cosphi;
secphi = 1 / cosphi;

% Initialize
P_nm = zeros(n+3,1);
dP_nm = zeros(n+3,1);P_nm(1:n+1) = legendre(n, x); 
d2P_nm = zeros(n+3,1);


%MATLAB ones with (-1)^m factor (i.e. with the Condon-Shortley phase)
if GFE_nxm(1) > 4
    P_nm(1:n+1) = legendre(n, x); 
    %P_nm(1:n+1) = recursive_legendre_vec(n, x); %not working yet
elseif GFE_nxm(1) <= 4
    P_nm(1:n+1) = explicit_legendre(n, x);
end


% remove the (-1)^m factor of the MATLAB definition
for m = 0:n
    P_nm(m+1) =  (-1)^m * P_nm(m+1);
end

%% d P_nm
for m = 0:n
    dP_nm(m+1)  =  P_nm(m+2) - m * tanphi * P_nm(m+1); % with chain rule
end

%% d2 P_nm
for m = 0:n
    d2P_nm(m+1) =  P_nm(m+3) - (2*m + 1) * tanphi * P_nm(m+2) + m*(m * tanphi^2 - secphi^2) * P_nm(m+2);
end

%% Normalize
for m = 0:n

    alpha_nm = alpha_nm_matrix(n+1, m+1);

    d2P_nm(m+1) = d2P_nm(m+1) / alpha_nm;
    dP_nm(m+1)  =  dP_nm(m+1) / alpha_nm;
    P_nm(m+1)   =   P_nm(m+1) / alpha_nm;
end

end


%% Compute explicitly the unnormalized associated Legendre polynomials up to degree n = 4 and order m = 4 at x = sin(latitude)
% This behaves similarly to Matlab built in one, so we have to remove (or add?) the Condon-Shortley phase later
function P_vec = explicit_legendre(n, x)

% Check inputs are within range
if (n < 0 || n > 4)
    error('Degree must be between 0 and 5.')
end

% The square root of (1 - x^2), appears frequently in the formulae
s = sqrt(1 - x^2);

% Unnormalized associated Legendre polynomials up to degree n and all corresponding orders
switch n
    case 0
        P_vec = 1;
    case 1
        P_vec = [x; -s];
    case 2
        P_vec = [0.5*(3*x^2-1); -3*x*s; 3*s^2];
    case 3
        P_vec = [0.5*(5*x^3-3*x); -1.5*(5*x^2-1)*s; 15*x*s^2; -15*s^3];
    case 4
        P_vec = [0.125*(35*x^4-30*x^2+3); -2.5*(7*x^3-3*x)*s; 7.5*(7*x^2-1)*s^2; -105*x*s^3; 105*s^4];
    %case 5 WRONG the number 4
    %    P_vec = [0.125*(63*x^5-70*x^3+15*x); -1.875*(21*x^4-14*x^2+1)*s; 52.5*(3*x^3-x)*s^2; 15*x*(1 - x^2)^2; 945*x*s^4; -945*s^5];
end

end


% Recursive implementation 


% This are the first few of the one we should get

%     P00 = 1;
%     P10 = x;
%     P11 = sqrt(1-x^2);
%     P20 = 0.5*(3*x^2-1);
%     P21 = 3*x*sqrt(1-x^2);
%     P22 = 3*(1-x^2);
%     P30 = 0.5*(5*x^3-3*x);
%     P31 = 1.5*(5*x^2-1)*P11;
%     P32 = 5*x*P22;
%     P33 = 5*3*(1-x^2)*sqrt(1-x^2);


%dP_nm(m+1) = ( sqrt(1-x^2) * P_nm(m+2) - m * x * P_nm(m+1)) / (1 - x^2); %without chain rule (i.e. cosphi factor)
