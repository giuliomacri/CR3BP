% Find the indices just after the 1st n intersections with the given plane occur
function index = Poincare_counter(plane, n, yy, warn)

% Get the normal vector of the given plane: ax + by + cz = d
a = plane(1);
b = plane(2);
c = plane(3);
d = plane(4);

% initialize counters
count = 0;
index = [];

% loop over each point in the trajectory
for i = 2:length(yy(:,1))
    % check if the trajectory intersects the plane
    if ((yy(i-1,1)*a + yy(i-1,2)*b + yy(i-1,3)*c - d) * (yy(i,1)*a + yy(i,2)*b + yy(i,3)*c - d)) < 0 
        count = count + 1;
        index(count) = i ; 
        if count == n % for the nth intersection
            break % exit the loop after the nth intersection
        end
    end
end


if nargin <= 3
    warn = 0;
end
if count < n && warn == 1
    warning('Number of crossings found is only %d < %d', count, n);
end
