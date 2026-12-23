function [r_inertial, v_inertial] = synodic2inertial(r_synodic, v_synodic, t, shift)

global mu

% Move x to baricenter
if nargin <= 3
    shift = 0;
end

% if shift == 1
% r_synodic(1) = r_synodic(1) - (1-mu);
% end

% Constants
% omega = 2*pi;
omega = 1;

% Rotation matrix
R = [cos(omega*t), -sin(omega*t), 0;
    sin(omega*t), cos(omega*t), 0;
    0, 0, 1];

Rdot = [-sin(omega*t), -cos(omega*t), 0;
    cos(omega*t), -sin(omega*t), 0;
    0, 0, 0];

% Convert position to inertial frame
r_inertial = R * r_synodic';

% Convert velocity to inertial frame
%v_inertial =  v_synodic' + cross([0, 0, omega], r_inertial)';
 v_inertial = R * v_synodic' + Rdot * r_synodic';


% Moon position in inertial
% r_s_moon = [-(1-mu), 0, 0];
% r_i_moon = R * r_s_moon';
% v_i_moon = Rdot * r_s_moon';

%v_i_moon = cross([0, 0, omega], r_i_moon)';
%v_i_moon = cross([0, 0, omega], [-(1-mu), 0, 0])';
%moon_pos = [r_i_moon; v_i_moon];


 
 % if shift == 1
 %     r_inertial = r_inertial - r_i_moon;
 %     v_inertial = v_inertial - v_i_moon ;
 % end

end
