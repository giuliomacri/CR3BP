function [mu, r_eq, degree, order, c, s] = load_sha(filename)
% open file for reading (MATLAB default mode)
f = fopen(filename);
% read header line
r_eq = fscanf(f, '%g,', 1);
mu = fscanf(f, '%g,', 1);
degree = fscanf(f, '%*g, %d,', 1);
order = fscanf(f, '%d,', 1);
normalized = fscanf(f, '%d,', 1);
% c at degree = 0 and order = 0 is defined as 1
c(1,1) = 1;
if (normalized > 1)
    fprintf('This file uses a nonstandard normalization.\n\n')
    degree = -1;
    order = -1;
    return
end
% iterate from 'degree' 1 to degree
for n = 1:degree
    ni = n+1; % the value of n to be used as an array index
    % if normalized flag is not present, calculate normalization
    % factor at order = 0 using recursive method defined by Adamo
    if (normalized==0)
        % Because the files load in coefficients across rows and
        % then down, we seed each row by using factor for order 0
        normfac = 1/sqrt(2*n+1);
end
    %iterate from 'order' 0 to n
    for m = 0:n
        mi = m+1; % the value of m to be used as an array index
        % read one line
        c(ni,mi) = fscanf(f, '%*g, %*g %*d, %*d, %g,', 1);
        s(ni,mi) = fscanf(f, '%g,', 1);
        % if normalized flag is not present, apply normalization
        if (normalized==0)
            c(ni,mi) = c(ni,mi) * normfac;
            s(ni,mi) = s(ni,mi) * normfac;
            % calculate factor for next order
            normfac = normfac*sqrt((n+m+1)*(n-m)/(1+(m==0)));
        end     
    end
end
fclose(f);
return
