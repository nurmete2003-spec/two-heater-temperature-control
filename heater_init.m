%% HEATER_INIT  Workspace variables for the Simulink/Simscape model 'heater'
% Run the main design script (two_heater_4state_control_PPI) once first,
% so that two_heater_4state_ppi_workspace.mat exists.
% Then run this script BEFORE every simulation.
clear; clc;
load('two_heater_4state_ppi_workspace.mat');
% provides: A B C D Kx_ppi Ki_ppi K_lqr N_lqr L x_eq u_eq p simcfg

%% 1) CONTROLLER SETTINGS
ctrl_sel  = 1;                         % 1 = PP+I, 2 = LQR
Ts        = 0.1;                       % controller/observer sample time [s] (10 Hz)
poles_obs = [-0.40 -0.45 -0.50 -0.55]; % same as in the design script

%% 2) DISCRETE MODEL AND OBSERVER
sysd = c2d(ss(A,B,C,zeros(2)),Ts,'zoh');
Ad = sysd.A;
Bd = sysd.B;
Ld = place(Ad',C',exp(poles_obs*Ts))';
assert(all(abs(eig(Ad-Ld*C)) < 1), 'Discrete observer is not stable.');

Ad_aug = [Ad, zeros(4,2); -Ts*C, eye(2)];
Bd_aug = [Bd; zeros(2)];
assert(all(abs(eig(Ad_aug-Bd_aug*[Kx_ppi Ki_ppi])) < 1), ...
    'Discrete PP+I loop is not stable.');

%% 3) REFERENCE AND DISTURBANCE SCHEDULE (same as design script)
breaks    = simcfg.breaks;       % [0 100 500 900 1300 1700 2100]
ref_steps = simcfg.ref_steps;    % sensor reference deviations [K]
heat_dist = simcfg.heat_dist;    % extra heat on heaters [W]

% Realistic observer conditions (same as the design script)
noise_amp = simcfg.sensor_noise_amp;      % sensor noise amplitude [K]
noise_var = noise_amp^2;                  % variance for a Random Number block [K^2]
xhat0     = -simcfg.observer_init_error;  % initial observer state (deviation) [K]

%% 4) SIMSCAPE BLOCK PARAMETERS (type these names into the block dialogs)
% Heater thermal masses
m_h1  = p.m(1);   cp_h1 = p.cp(1);   T0_h1 = x_eq(1);   % 0.004 kg, 900, 323.15 K
m_h2  = p.m(2);   cp_h2 = p.cp(2);   T0_h2 = x_eq(2);   % 0.0045 kg, 900, 313.15 K

% Sensor thermal masses (small, so the sensor draws almost no heat)
m_s   = 1e-5;     cp_s  = 1000;                         % C_s = 0.01 J/K
T0_s1 = x_eq(3);  T0_s2 = x_eq(4);

% Sensor thermal resistances: tau = R_s * C_s
R_s1  = p.tau_c(1)/(m_s*cp_s);                          % K/W
R_s2  = p.tau_c(2)/(m_s*cp_s);

% Heater <-> ambient
A_h1  = p.A(1);   h_amb1 = p.U(1);   eps_sig1 = p.epsilon(1)*p.sigma;
A_h2  = p.A(2);   h_amb2 = p.U(2);   eps_sig2 = p.epsilon(2)*p.sigma;

% Heater <-> heater
A_12     = p.As;
h_12     = p.U12;
eps_sig12 = p.eps12*p.sigma;

% Ambient temperature
T_amb = p.T_inf;

%% 4b) REALISM SETTINGS (defaults = ideal case; change ONLY these two lines for the tests)   % <-- EKLENDI
% sigma_n : standard deviation of the measurement noise added in front of the               % <-- EKLENDI
%           controller [K]  (Random Number block: Variance = sigma_n^2, Sample time = Ts)   % <-- EKLENDI
% k_h_amb : multiplier on the PLANT's ambient convection coefficient                         % <-- EKLENDI
%           (1 = same as the design model, 1.3 = +30 %). The controller block               % <-- EKLENDI
%           keeps the design values, so this creates a plant/model mismatch.                % <-- EKLENDI
sigma_n = 0;                                                                                 % <-- EKLENDI
k_h_amb = 1.0;                                                                               % <-- EKLENDI
h_amb1 = k_h_amb*h_amb1;                                                                     % <-- EKLENDI
h_amb2 = k_h_amb*h_amb2;                                                                     % <-- EKLENDI

%% 5) SOLVER SETTINGS
if bdIsLoaded('heater')
    set_param('heater','StopTime',num2str(simcfg.breaks(end)), ...
        'SolverType','Variable-step','Solver','ode23t', ...
        'MaxStep','0.1');
else
    warning('Model "heater" is not open: set solver (ode23t, max step 0.1, stop 2100) manually.');
end
fprintf('Ts = %.3g s (%.3g Hz), ctrl_sel = %d\n', Ts, 1/Ts, ctrl_sel);
fprintf('sigma_n = %.3g K, k_h_amb = %.3g\n', sigma_n, k_h_amb);   % <-- EKLENDI
fprintf('R_s1 = %.4g K/W, R_s2 = %.4g K/W\n', R_s1, R_s2);
fprintf('eps*sigma: %.4e, %.4e, heater-heater: %.4e\n', eps_sig1, eps_sig2, eps_sig12);

%% 6) DISCRETE POLE MAGNITUDES (printed only, never stops the script)
z_ppi = max(abs(eig(Ad_aug-Bd_aug*[Kx_ppi Ki_ppi])));
z_lqr = max(abs(eig(Ad-Bd*K_lqr)));
z_obs = max(abs(eig(Ad-Ld*C)));
fprintf('max |z|: PP+I = %.4f, LQR = %.4f, observer = %.4f\n', z_ppi, z_lqr, z_obs);
if z_lqr >= 1
    warning('Discrete LQR loop is not stable (max |z| = %.4f).', z_lqr);
end