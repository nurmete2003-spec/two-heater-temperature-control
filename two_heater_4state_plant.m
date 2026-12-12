function two_heater_4state_plant()
%% TWO-HEATER SYSTEM: 4-STATE PLANT (HEATERS + SENSOR LAG)
% States   x = [TH1; TH2; TS1; TS2]   (K)   heater and sensor temperatures
% Inputs   u = [u1; u2]               (W)   heater powers
% Outputs  y = [TS1; TS2]             (K)   only the sensors are measured
%
% This file covers ONLY the plant: model, equilibrium, linearization,
% controllability/observability and a linear-vs-nonlinear check.
% Controller, observer, integral action and LQR are NOT included.
% Values marked TODO are design decisions that you must make and justify.

clc;
close all;

%% 0) PHYSICAL PARAMETERS (heater part kept from your previous model)

p.T_inf = 296.15;

p.m   = [0.004; 0.0045];
p.cp  = [900; 900];
p.Cth = p.m .* p.cp;

p.U  = [8; 8];
p.A  = [1.5e-3; 1.5e-3];

p.As  = 4.0e-4;
p.U12 = 5.0;

p.epsilon = [0.90; 0.90];
p.sigma   = 5.670374419e-8;
p.eps12   = 1/(1/p.epsilon(1) + 1/p.epsilon(2) - 1);

p.u_min = [0; 0];
p.u_max = [5; 5];

% TODO: sensor time constants [s]. Choose them from the literature and
% justify the choice in the report. Sources disagree by roughly 10x
% (about 9 s vs about 90 s), so this choice matters for pole, observer
% and sampling-time selection.
p.tau_c = [NaN; NaN];

assert(all(isfinite(p.tau_c) & p.tau_c > 0), ...
    'Set p.tau_c (sensor time constants) before running.');


%% 1) NONLINEAR MODEL

f_nl = @(x,u,d) thermal_rhs4(x,u,d,p);


%% 2) EQUILIBRIUM POINT
% At steady state TS = TH, because the sensor only follows the heater
% and draws no heat from it. Heater powers are therefore the same as in
% the 2-state model.

TH_eq = [323.15; 313.15];
x_eq  = [TH_eq; TH_eq];

q_amb_eq = p.U.*p.A.*(TH_eq-p.T_inf) + ...
    p.epsilon.*p.sigma.*p.A.*(TH_eq.^4-p.T_inf^4);

q_12_eq = p.U12*p.As*(TH_eq(1)-TH_eq(2)) + ...
    p.eps12*p.sigma*p.As*(TH_eq(1)^4-TH_eq(2)^4);

u_eq = q_amb_eq + [q_12_eq; -q_12_eq];

assert(all(u_eq >= p.u_min & u_eq <= p.u_max), ...
    'Equilibrium is outside actuator limits.');

assert(norm(f_nl(x_eq,u_eq,[0;0]),inf) < 1e-10, ...
    'Equilibrium check failed.');

fprintf('\n===== EQUILIBRIUM POINT =====\n');
disp('x_eq [K] = ');  disp(x_eq);
disp('u_eq [W] = ');  disp(u_eq);


%% 3) LINEARIZATION (symbolic Jacobian, as in the 2-state code)

syms T1 T2 S1 S2 u1 u2 real

TH_s = [T1; T2];

qamb_s = p.U.*p.A.*(TH_s-p.T_inf) + ...
    p.epsilon.*p.sigma.*p.A.*(TH_s.^4-p.T_inf^4);

q12_s = p.U12*p.As*(T1-T2) + ...
    p.eps12*p.sigma*p.As*(T1^4-T2^4);

fH = ([u1;u2]-qamb_s-[q12_s;-q12_s])./p.Cth;
fS = (TH_s-[S1;S2])./p.tau_c;

f_s = [fH; fS];

vars = [T1 T2 S1 S2 u1 u2];
vals = [x_eq(1) x_eq(2) x_eq(3) x_eq(4) u_eq(1) u_eq(2)];

A = double(subs(jacobian(f_s,[T1;T2;S1;S2]),vars,vals));
B = double(subs(jacobian(f_s,[u1;u2]),vars,vals));

C = [zeros(2), eye(2)];     % only sensors are measured
D = zeros(2);

fprintf('\n===== LINEARIZED 4-STATE SYSTEM =====\n');
disp('A = ');  disp(A);
disp('B = ');  disp(B);
disp('C = ');  disp(C);

ev = eig(A);
disp('Open-loop eigenvalues [1/s] = ');
disp(ev);

fprintf('Slowest / fastest pole magnitude ratio = %.1f\n', ...
    max(abs(ev))/min(abs(ev)));


%% 4) CONTROLLABILITY AND OBSERVABILITY

n  = size(A,1);
Co = ctrb(A,B);
Ob = obsv(A,C);

fprintf('\n===== SYSTEM ANALYSIS =====\n');
fprintf('rank(ctrb(A,B)) = %d/%d\n', rank(Co), n);
fprintf('rank(obsv(A,C)) = %d/%d\n', rank(Ob), n);
fprintf('cond(ctrb) = %.3g, cond(obsv) = %.3g\n', cond(Co), cond(Ob));
% Large condition numbers mean the rank test is numerically fragile.
% If that happens, also check PBH or scale the states.

assert(rank(Co)==n, 'System is not fully controllable.');
assert(rank(Ob)==n, 'System is not fully observable.');


%% 5) CHECK: LINEAR MODEL vs NONLINEAR MODEL (small input step)

du = [0.05; 0];                    % small step around equilibrium [W]
t  = linspace(0,600,601)';

opts = odeset('RelTol',1e-8,'AbsTol',1e-10);

[~,xn] = ode15s(@(tt,x) f_nl(x,u_eq+du,[0;0]), t, x_eq, opts);
y_nl = xn(:,3:4) - x_eq(3:4)';

y_lin = lsim(ss(A,B,C,D), repmat(du',numel(t),1), t);

fprintf('\nMax |linear - nonlinear| sensor deviation [K] = %.3g\n', ...
    max(abs(y_lin - y_nl),[],'all'));

figure('Name','Linearization check','Color','w');
for k = 1:2
    subplot(2,1,k);
    plot(t,y_nl(:,k),'b-','LineWidth',1.5); hold on;
    plot(t,y_lin(:,k),'r--','LineWidth',1.5);
    grid on;
    xlabel('Time [s]');
    ylabel(sprintf('TS%d deviation [K]',k));
    title(sprintf('Sensor %d: response to u1 step of %.2f W',k,du(1)));
    legend('Nonlinear','Linearized','Location','best');
end


%% 6) EXPORT

assignin('base','A',A);
assignin('base','B',B);
assignin('base','C',C);
assignin('base','D',D);
assignin('base','x_eq',x_eq);
assignin('base','u_eq',u_eq);
assignin('base','thermal_params',p);

save('two_heater_4state_plant.mat','A','B','C','D','x_eq','u_eq','p');

fprintf('\n===== PLANT SECTION COMPLETED =====\n');

% NEXT STEPS (your design decisions, not included here):
%  - state feedback with integral action on the sensor outputs
%  - full-order observer using y = [TS1; TS2]
%  - LQR weights Q, R and comparison with pole placement
%  - sampling time Ts and discretization

end


%% =========================================================
% LOCAL FUNCTIONS
%% =========================================================

function xdot = thermal_rhs4(x,u,d,p)

    TH = x(1:2);
    TS = x(3:4);

    q_amb = p.U.*p.A.*(TH-p.T_inf) + ...
        p.epsilon.*p.sigma.*p.A.*(TH.^4-p.T_inf^4);

    q12 = p.U12*p.As*(TH(1)-TH(2)) + ...
        p.eps12*p.sigma*p.As*(TH(1)^4-TH(2)^4);

    dTH = (u+d-q_amb-[q12;-q12])./p.Cth;
    dTS = (TH-TS)./p.tau_c;

    xdot = [dTH; dTS];

end
