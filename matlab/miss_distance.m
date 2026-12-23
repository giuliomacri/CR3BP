function d_RL = miss_distance(mu, yy, Cj_target)

if nargin <= 2
    Cj_target = [];
end

% Check miss distance d as in R&L
d_RL = norm(yy(1,1:3) - yy(end,1:3)) / norm(yy(1,1:3)) + ...
    norm(yy(1,4:6) - yy(end,4:6)) / norm(yy(1,4:6));

if ~isempty(Cj_target)
    Cj_X0 = Jacobi_constant_Moon(mu, yy(1,:));
    d_RL = d_RL + norm((Cj_X0 - Cj_target) / Cj_target);
end

fprintf('Normalized miss distance is d = %.3e\n', d_RL);

end
