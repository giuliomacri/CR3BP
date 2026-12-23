%% Modify this function to set the desired coordinates of the Earth and Moon in the relative scripts
% WARNING: this affects only for the scripts with the Moon gravity field, otherwise the system origin is the COM.
% WARNING: if you change Earth Position the Lunar gravity field may be badly oriented!
function [x_E, x_M, x_com] = body_position_CR3BP(mu)

x_E = 1;
x_M = 0;
x_com = x_E * (1-mu) + x_M * mu;


end
