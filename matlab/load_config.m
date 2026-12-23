%% System configuration
% Every script calls this file to get the mass parameter, radii, distance
% and folder of the chosen system. Choose the system before running a
% script, for example
%
%   setenv('CR3BP_SYSTEM', 'GANYMEDE'); DC_Lyapunov_family
%
% The environment variable survives the "clear all" at the top of the
% scripts. Without it the Earth-Moon system is used.

system = upper(strtrim(getenv('CR3BP_SYSTEM')));
if isempty(system)
    system = 'MOON';
end


if strcmp(system, 'MOON')

    config.mu = 0.0121505856; %Earth-Moon
    config.r1 = 6371; %km
    config.r2 =  1738; %km
    config.d = 384400; %km
    config.period = 375190.258663027 *2*pi; % period = 2pi in seconds
    config.label1 = 'Earth';
    config.label2 = 'Moon';
    config.folder = 'MOON';

elseif strcmp(system, 'GANYMEDE')

    config.mu = 7.804e-5; %Jupiter-Ganymede
    config.r1 = 69911;
    config.r2 =  2634.1;
    config.d = 1070000; %Jupiter radius, Ganymede radius, J-G distance in km
    config.period = 6.165e5; % period = 2pi in seconds
    config.label1 = 'Jupiter';
    config.label2 = 'Ganymede';
    config.folder = 'GANYMEDE';

else
    error('CR3BP_SYSTEM must be MOON or GANYMEDE, not "%s".', system);
end
