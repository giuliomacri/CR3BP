%% Symmetries of the CR3BP
% (1) Symmetry wrt xy plane: 	    (x(t), y(t), z(t)) \mapsto (x(t), y(t), -z(t)),
% (2) Symmetry wrt to time:       	(x(t), y(t), z(t)) \mapsto (x(-t), -y(-t), z(-t)),
% (3) Symmetry wrt mass parameter:	(x(t), y(t), z(t);\mu) \mapsto (-x(t), -y(t), z(t);1-\mu)
% Also allows to move to the Moon centered frame by adding input sign_com2moon

function X0 = symmetries_CR3BP(X0, sym_id, sign_com2moon)

if nargin == 3
    X0 = com2moon(X0, sign_com2moon);
end

if sym_id == 1
idx = [3 6];
elseif sym_id == 3
idx = [1 2 4 5];
elseif isequal(sym_id, [1 3]) % Add condition for both symmetries
idx = [1 2 3 4 5 6]; % Combine idx values for sym_id 1 and 3
else
error('Invalid sym_id');
end

X0(:,idx) = - X0(:,idx);

end
