%% Create LaTeX table
% xyz specifies which initial position/velocity to print, e.g xyz = [1,5]
% if you want to show x_0 and vy_0 in the table

function LaTeX_table_maker(xyz, bif, X_family, X_period, X_Jacobi,  X_stab)


range = 1: floor(length(X_family)/12) : length(X_family);

% Add eventual bifurcations
if bif ~= 0
range = unique(sort([range, bif]));
end

A = abs(X_stab);

%% Remove closest to one
% Initialize the sorted array
A_sorted = zeros(size(A));

% Loop over each row of the array
for i = 1:size(A,1)
    % Find the index of the element closest to 1
    [~,idx] = min(abs(A(i,:)-1));
    
    % Remove the element at that index
    A_row = A(i,:);
    A_row(idx) = [];
    
    % Sort the remaining elements of the row
    A_row_sorted = sort(A_row);

    % Store the sorted row in the output array
    A_sorted(i,1:2) = A_row_sorted;
end


if length(xyz) == 2

    T = table(X_family(range,xyz(1)), X_family(range,xyz(2)),...
        X_period(range), X_Jacobi(range), A_sorted(range,1), A_sorted(range,2) );

elseif length(xyz) == 3

    T = table(X_family(range,xyz(1)), X_family(range,xyz(2)), X_family(range,xyz(3)), ...
        X_period(range), X_Jacobi(range), A_sorted(range,1), A_sorted(range,2) );

elseif length(xyz) == 5

    T = table(X_family(range,xyz(1)), X_family(range,xyz(2)), X_family(range,xyz(3)), ...
              X_family(range,xyz(4)), X_family(range,xyz(5)),...
              X_period(range), X_Jacobi(range), A_sorted(range,1), A_sorted(range,2) );

elseif length(xyz) == 6

    T = table(X_family(range,xyz(1)), X_family(range,xyz(2)), X_family(range,xyz(3)), ...
              X_family(range,xyz(4)), X_family(range,xyz(5)), X_family(range,xyz(6)),...
              X_period(range), X_Jacobi(range), A_sorted(range,1), A_sorted(range,2) );
end


table2LaTeX(T)
