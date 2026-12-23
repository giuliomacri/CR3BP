function [index_Cj] = Jacobi_closest_finder(Cj, L, varargin)
% Finds the indices of the rows with the closest Jacobi constants in the specified family (default: Lyapunov)

load_config;
data_folder = config.folder;


if isempty(varargin)
    family = "Lyapunov";
elseif length(varargin) == 1
    family = varargin{1};
else
    error("Invalid number of input arguments");
end

if family == "Lyapunov"
    if L == 1
        load(fullfile(data_folder, "Lyapunov_family_L1.mat"), "Lyapunov_Jacobi");
    elseif L == 2
        load(fullfile(data_folder, "Lyapunov_family_L2.mat"), "Lyapunov_Jacobi");
    elseif L == 3
        load(fullfile(data_folder, "Lyapunov_family_L3.mat"), "Lyapunov_Jacobi");
    else
        error("Invalid Lagrange point specified for Lyapunov family");
    end
elseif family == "Halo"
    if L == 1
        load(fullfile(data_folder,"Halo_family_north_L1.mat"), "Halo_Jacobi");
    elseif L == 2
        load(fullfile(data_folder,"Halo_family_north_L2.mat"), "Halo_Jacobi");
    else
        error("Invalid Lagrange point specified for Halo family");
    end
else
    error("Invalid family specified");
end

% Absolute difference between the target Cj and the values of the family
if family == "Lyapunov"
    diff = abs(Lyapunov_Jacobi - Cj);
elseif family == "Halo"
    diff = abs(Halo_Jacobi - Cj);
end

% Find the index of the minimum difference
[~, index_Cj] = min(diff);

end
