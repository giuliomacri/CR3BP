% Take 2 trajectories and find the index on the first one (tt1, yy1) that is closest:
% mode = 'phase', default: in phase space to the reference trajectory (t0, y0)
% mode = 'physical'      : in physical space to the reference trajectory (t0, y0)
% sample_size allows to check only samples of the arrays for speed
function [index1, index0, min_dist] = closest_approach(tt1, yy1, tt0, yy0, mode, sample_size, threshold)

if nargin < 5
    mode = 'phase';
end

if nargin < 6 || isempty(sample_size)
    %idx1 = 1:length(tt1);
    %idx0 = 1:length(tt0);
else 
    idx1 = round(linspace(1, length(tt1), sample_size));
    idx0 = round(linspace(1, length(tt0), sample_size));

    yy1 = yy1(idx1,:);
    yy0 = yy0(idx0,:);
end

if nargin < 7
    threshold = 1e4 / 384400; % Set a default threshold distance value (e.g., 10^4 km)
end


% Compute distance array for the filtered set of data points
if strcmp(mode, 'phase')

     % Find the index of the closest pair of data points
     dist_array = pdist2(yy1, yy0);
    [min_dist, ind2D] = min(dist_array(:));
    [index1, index0] = ind2sub(size(dist_array), ind2D);
    
    % tentative
    %  [idx, min_dist] = knnsearch(yy1, yy0);


elseif strcmp(mode, 'physical')
    [apogee_dist, ~] = max(vecnorm(yy0(:,1:3), 2, 2));
    dist_to_apogee = pdist2(vecnorm(yy1(:,1:3), 2, 2), apogee_dist);
    near_apogee_indices = find(dist_to_apogee <= threshold);
    filtered_yy1 = yy1(near_apogee_indices, :);
    dist_array = pdist2(filtered_yy1(:,1:3), yy0(:,1:3));

    
    % Find the index of the closest pair of data points
    [min_dist, ind2D] = min(dist_array(:));
    [ind_s1, ind_s0] = ind2sub(size(dist_array), ind2D);
    
    if min_dist < 10 / 384000
        index1 = idx1(near_apogee_indices(ind_s1));
        index0 = idx0(ind_s0);
    else
        index1 = [];
        index0 = [];
    end
else
    error('Invalid mode. Allowed values are "phase" and "physical".');
end


end
