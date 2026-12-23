%% Load Lunar Gravity model
function [mu, RM, C, S] = load_LGM()


% Load GRAIL GL0660B model
[GmM, RMkm, ~, ~, C, S] = load_sha('Moon_gravity_models/GL0660B/jggrx_0660b_sha.tab');

RM = RMkm/384400;

% Earth data from Earth Gravity Model 96 (EGM96)
GmE = 3.98600441500000E+05;
%REkm = 6.37813630000000E+03;

% Computed mu
mu = GmM/(GmE + GmM);

end


% Load L150Q1 model
%[GmM, RMkm, ~, ~, C, S] = load_sha('Moon_gravity_models/L150Q1/jgl150q1.sha');

%mu = 0.01215058655960256; % Russel and Lara
