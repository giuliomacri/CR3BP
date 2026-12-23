%% Switch from CR3BP c.o.m coordinates to Moon centered (sign = 1) and viceversa (sign = -1)
function X = com2moon(X, sign)

global mu

X(:,1) = X(:,1) - sign*(1-mu);

end
