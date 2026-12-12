function two_heater_4state_control_PPI()
%% TWO-HEATER SYSTEM: 4-STATE MODEL, PP+INTEGRAL AND LQR
% States   x = [TH1; TH2; TS1; TS2]   (K)   heater and sensor temperatures
% Inputs   u = [u1; u2]               (W)   heater powers
% Outputs  y = [TS1; TS2]             (K)   only sensors are measured
%
% Control law (both controllers):
%   u = u_eq - Kx*xhat - Ki*xi + N*r_delta,   saturated to [0, 5] W
%   xi_dot = r_delta - y_delta                (integrator, PP+I only)
% Observer:
%   xhat_dot = A*xhat + B*(u-u_eq) + L*(y_delta - C*xhat)
%
% PP+I : Ki from augmented pole-placement design, N = 0
% LQR  : Ki = 0, N = DC precompensator (no integral)
%
% Temperatures: Kelvin internally, Celsius in figures.

clc;
close all;

%% 0) PHYSICAL PARAMETERS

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

% Sensor time constants [s] (cite your source in the report)
p.tau_c = [10; 10];


%% 1) NONLINEAR MODEL

f_nl = @(x,u,d) thermal_rhs4(x,u,d,p);


%% 2) EQUILIBRIUM POINT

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


%% 3) LINEARIZATION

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

C = [zeros(2), eye(2)];
D = zeros(2);

fprintf('\n===== LINEARIZED 4-STATE SYSTEM =====\n');
disp('A = ');  disp(A);
disp('B = ');  disp(B);
disp('C = ');  disp(C);
disp('Open-loop eigenvalues [1/s] = ');
disp(eig(A));


%% 4) CONTROLLABILITY AND OBSERVABILITY

n  = size(A,1);
Co = ctrb(A,B);
Ob = obsv(A,C);

fprintf('\n===== SYSTEM ANALYSIS =====\n');
fprintf('rank(ctrb(A,B)) = %d/%d\n', rank(Co), n);
fprintf('rank(obsv(A,C)) = %d/%d\n', rank(Ob), n);

assert(rank(Co)==n, 'System is not fully controllable.');
assert(rank(Ob)==n, 'System is not fully observable.');

% Augmented system [x; xi], xi_dot = r - C*x, must be controllable too
Aaug = [A, zeros(4,2); -C, zeros(2)];
Baug = [B; zeros(2)];
fprintf('rank(ctrb(Aaug,Baug)) = %d/6\n', rank(ctrb(Aaug,Baug)));
assert(rank(ctrb(Aaug,Baug))==6, 'Augmented system is not controllable.');


%% 5) DESIGN CHOICES  (starting values: tune them and justify in report)

% Pole placement + integral: one triple per heater channel
% [heater pole, integrator pole, sensor pole], all distinct
poles_ppi1 = [-0.04 -0.05 -0.10];   % channel 1: [TH1 TS1 xi1]
poles_ppi2 = [-0.04 -0.05 -0.10];   % channel 2: [TH2 TS2 xi2]

% LQR weights on [TH1 TH2 TS1 TS2] and [u1 u2]
Q_lqr = diag([0.01 0.01 0.5 0.5]);
R_lqr = diag([20 20]);

% Observer poles: several times faster than the fastest closed-loop pole
poles_obs = [-0.40 -0.45 -0.50 -0.55];

assert(numel(unique(poles_ppi1)) == 3 && numel(unique(poles_ppi2)) == 3, ...
    'Each PP+I channel needs three distinct poles.');
assert(numel(unique(poles_obs)) == 4, 'poles_obs must be distinct.');


%% 6) POLE PLACEMENT + INTEGRAL
% Per channel ch: states [TH_ch; TS_ch; xi_ch], xi_dot = r - TS_ch

poles_ppi = {poles_ppi1, poles_ppi2};

Kx_ppi = zeros(2,4);
Ki_ppi = zeros(2,2);

for ch = 1:2

    ix = [ch, ch+2];

    A_ch = [A(ix,ix), zeros(2,1);
            0, -1, 0];
    B_ch = [B(ix,ch); 0];

    k_ch = place(A_ch, B_ch, poles_ppi{ch});

    Kx_ppi(ch,ix)   = k_ch(1:2);
    Ki_ppi(ch,ch)   = k_ch(3);

end

Acl_ppi_aug = [A-B*Kx_ppi, -B*Ki_ppi;
               -C,          zeros(2)];

fprintf('\n===== POLE PLACEMENT + INTEGRAL =====\n');
disp('Kx_ppi = ');  disp(Kx_ppi);
disp('Ki_ppi = ');  disp(Ki_ppi);
disp('Augmented closed-loop poles = ');  disp(eig(Acl_ppi_aug));


%% 7) LQR (NO INTEGRAL)

[K_lqr,~,lqr_poles] = lqr(A,B,Q_lqr,R_lqr);
Acl_lqr = A-B*K_lqr;
N_lqr   = -inv(C*(Acl_lqr\B));

fprintf('\n===== LQR =====\n');
disp('K_lqr = ');  disp(K_lqr);
disp('N_lqr = ');  disp(N_lqr);
disp('LQR closed-loop poles = ');  disp(lqr_poles);


%% 8) LUENBERGER OBSERVER

L = place(A',C',poles_obs)';
A_error = A-L*C;

fprintf('\n===== LUENBERGER OBSERVER =====\n');
disp('L = ');  disp(L);
disp('Observer eigenvalues = ');  disp(eig(A_error));


%% 9) COMBINED CLOSED-LOOP MODELS

ANew_cl_lqr = [A_error, zeros(4); B*K_lqr, A-B*K_lqr];

% PP+I: state [e(4); x(4); xi(2)]
ANew_cl_ppi = [A_error,      zeros(4),  zeros(4,2);
               B*Kx_ppi,     A-B*Kx_ppi, -B*Ki_ppi;
               zeros(2,4),   -C,         zeros(2)];

fprintf('\n===== COMBINED CLOSED-LOOP POLES =====\n');
disp('PP + Integral = ');   disp(eig(ANew_cl_ppi));
disp('LQR = ');             disp(eig(ANew_cl_lqr));


%% 10) SIMULATION SCENARIO

simcfg.breaks = [0 100 500 900 1300 1700 2100];
simcfg.dt     = 0.5;

% Sensor reference deviations from equilibrium [K]
simcfg.ref_steps = [0 4 6 6 4 4;
                    0 3 3 5 3 3];

% Extra heat input on heaters [W] (disturbance from 1700 s)
simcfg.heat_dist = [0 0 0 0 0 0.09;
                    0 0 0 0 0 -0.035];

simcfg.ode_opts = odeset('RelTol',1e-8,'AbsTol',1e-10);

simcfg.observer_init_error = zeros(4,1);
simcfg.sensor_noise_amp    = 0;
simcfg.plant_p             = p;

ctrl_ppi = struct('Kx',Kx_ppi,  'Ki',Ki_ppi,  'N',zeros(2));
ctrl_lqr = struct('Kx',K_lqr,   'Ki',zeros(2),'N',N_lqr);

ctrls = {ctrl_ppi, ctrl_lqr};
names = {'PP + Integral','LQR'};
sty   = {'b-','r--'};
nc    = numel(ctrls);

res  = cell(1,nc);
base = cell(1,nc);

base_cfg = simcfg;
base_cfg.heat_dist(:) = 0;

for i = 1:nc
    res{i}  = run_nonlinear_case_gen(ctrls{i},L,A,B,C,x_eq,u_eq,simcfg);
    base{i} = run_nonlinear_case_gen(ctrls{i},L,A,B,C,x_eq,u_eq,base_cfg);
end

step_times = [100 500 900 1300 1700];
TS_eq = x_eq(3:4);
t_end = simcfg.breaks(end);


%% 11) FIGURE 1: REFERENCE TRACKING (SENSORS)

figure('Name','Reference Tracking','Color','w');

for k = 1:2
    subplot(2,1,k);
    for i = 1:nc
        plot(res{i}.t,res{i}.TS(k,:)-273.15,sty{i},'LineWidth',1.5);
        hold on;
    end
    plot(res{1}.t,res{1}.ref(k,:)-273.15,'k:','LineWidth',1.4);
    xline(step_times,':');
    grid on;
    xlim([0 t_end]);
    xlabel('Time [s]');
    ylabel(sprintf('TS%d [deg C]',k));
    title(sprintf('Sensor %d: Reference Tracking',k));
    legend([names,{'Reference'}],'Location','best');
end


%% 12) FIGURE 2: HEATER TEMPERATURES (UNMEASURED STATES)

figure('Name','Heater Temperatures','Color','w');

for k = 1:2
    subplot(2,1,k);
    for i = 1:nc
        plot(res{i}.t,res{i}.TH(k,:)-273.15,sty{i},'LineWidth',1.5);
        hold on;
    end
    xline(step_times,':');
    grid on;
    xlim([0 t_end]);
    xlabel('Time [s]');
    ylabel(sprintf('TH%d [deg C]',k));
    title(sprintf('Heater %d: Heater Temperature',k));
    legend(names,'Location','best');
end


%% 13) FIGURE 3: CONTROL EFFORT

figure('Name','Control Effort','Color','w');

for k = 1:2
    subplot(2,1,k);
    for i = 1:nc
        plot(res{i}.t,res{i}.u(k,:),sty{i},'LineWidth',1.5);
        hold on;
    end
    yline(p.u_max(k),'k:','Power limit');
    yline(p.u_min(k),'k:','Lower limit');
    ylim([-0.2, p.u_max(k)+0.5]);
    grid on;
    xlim([0 t_end]);
    xlabel('Time [s]');
    ylabel(sprintf('u%d [W]',k));
    title(sprintf('Heater %d: Control Effort',k));
    legend(names,'Location','best');
end


%% 14) FIGURE 4: DISTURBANCE EFFECT

figure('Name','Disturbance Effect','Color','w');

for k = 1:2
    subplot(2,1,k);
    for i = 1:nc
        id = res{i}.t >= 1700;
        plot(res{i}.t(id), ...
            res{i}.TS(k,id)-base{i}.TS(k,id),sty{i},'LineWidth',1.5);
        hold on;
    end
    yline(0,'k:','No disturbance effect');
    grid on;
    xlabel('Time [s]');
    ylabel(sprintf('TS%d deviation [K]',k));
    title(sprintf('Sensor %d: Disturbance Effect',k));
    legend(names,'Location','best');
end


%% 15) FIGURE 5: POLE MAP

figure('Name','Pole Map','Color','w');

pl = {eig(A), eig(Acl_ppi_aug), eig(Acl_lqr), eig(A_error)};
mk = {'ks','bo','r^','mx'};
nm = {'Open loop','PP + Integral','LQR','Observer'};

for i = 1:numel(pl)
    plot(real(pl{i}),imag(pl{i}),mk{i},'MarkerSize',9,'LineWidth',1.5);
    hold on;
end

xline(0,'k:');
grid on;
xlabel('Real [1/s]');
ylabel('Imaginary [1/s]');
title('Pole Locations');
legend(nm,'Location','best');


%% 16) TRACKING PERFORMANCE METRICS

event_times = [100 500 900 1300];
window_ends = [500 900 1300 1700];

metric_rows = {};
nrows = 0;

for j = 1:nc
    for k = 1:2
        for q = 1:numel(event_times)

            old_delta = simcfg.ref_steps(k,q);
            new_delta = simcfg.ref_steps(k,q+1);
            amp = new_delta-old_delta;

            if abs(amp) < eps
                continue;
            end

            nrows = nrows+1;
            metric_rows{nrows,1} = performance_step_row( ...
                res{j},k,names{j},event_times(q),window_ends(q), ...
                TS_eq(k)+old_delta,TS_eq(k)+new_delta,amp); %#ok<AGROW>
        end
    end
end

StepPerformance = vertcat(metric_rows{:});

disp('===== TRACKING PERFORMANCE =====');
disp(StepPerformance);
writetable(StepPerformance,'two_heater_4state_ppi_step_performance.csv');

DisturbancePerformance = disturbance_performance_table(res,base,names,1700);

disp('===== DISTURBANCE PERFORMANCE =====');
disp(DisturbancePerformance);
writetable(DisturbancePerformance,'two_heater_4state_ppi_disturbance_performance.csv');

for i = 1:nc
    fprintf('Peak powers %s [W] = \n',names{i});
    disp(max(res{i}.u,[],2));
    fprintf('Min  powers %s [W] = \n',names{i});
    disp(min(res{i}.u,[],2));
end


%% 17) FIGURE 6: CONTROLLER COMPARISON

mean_iae = nan(nc,2);
peak_u   = nan(nc,2);

for j = 1:nc
    peak_u(j,:) = max(res{j}.u,[],2)';
    for k = 1:2
        mask = strcmp(StepPerformance.Controller,names{j}) & ...
            StepPerformance.Heater==k;
        mean_iae(j,k) = mean(StepPerformance.IAE_Ks(mask),'omitnan');
    end
end

final_dev = reshape(abs(DisturbancePerformance.FinalDeviation_K),2,nc)';

figure('Name','Controller Comparison','Color','w');

subplot(1,3,1);
bar(mean_iae);
set(gca,'XTickLabel',names);
ylabel('Mean IAE [K s]');
title('Tracking Error');
legend('Heater 1','Heater 2');
grid on;

subplot(1,3,2);
bar(peak_u);
hold on;
yline(p.u_max(1),'k:','Power limit');
set(gca,'XTickLabel',names);
ylabel('Peak power [W]');
title('Control Effort');
legend('Heater 1','Heater 2');
grid on;

subplot(1,3,3);
bar(final_dev);
set(gca,'XTickLabel',names);
ylabel('Final deviation [K]');
title('Steady-State Disturbance Error');
legend('Heater 1','Heater 2');
grid on;


%% 18) ROBUSTNESS TEST (parameter mismatch, noise, observer error)

robustcfg = simcfg;

robustcfg.plant_p.m     = p.m*1.20;
robustcfg.plant_p.Cth   = robustcfg.plant_p.m.*p.cp;
robustcfg.plant_p.U     = p.U*0.85;
robustcfg.plant_p.T_inf = p.T_inf+2;
robustcfg.plant_p.tau_c = p.tau_c*1.5;

robustcfg.observer_init_error = [2;-1;2;-1];
robustcfg.sensor_noise_amp    = 0.05;

rob = cell(1,nc);
for i = 1:nc
    rob{i} = run_nonlinear_case_gen(ctrls{i},L,A,B,C,x_eq,u_eq,robustcfg);
end

figure('Name','Robustness Test','Color','w');

for k = 1:2
    subplot(2,1,k);
    for i = 1:nc
        plot(rob{i}.t,rob{i}.TS(k,:)-273.15,sty{i},'LineWidth',1.3);
        hold on;
    end
    plot(rob{1}.t,rob{1}.ref(k,:)-273.15,'k:','LineWidth',1.2);
    xline(step_times,':');
    grid on;
    xlim([0 t_end]);
    xlabel('Time [s]');
    ylabel('Temperature [deg C]');
    title(sprintf('Sensor %d: Robustness Test',k));
    legend([names,{'Reference'}],'Location','best');
end


%% 19) OBSERVER VALIDATION (all 4 states, PP+I controller)

obs_cfg = simcfg;
obs_cfg.observer_init_error = [2;-1;2;-1];
obs_cfg.sensor_noise_amp    = 0;
obs_cfg.heat_dist(:)        = 0;

obs_res = run_nonlinear_case_gen(ctrl_ppi,L,A,B,C,x_eq,u_eq,obs_cfg);

X_act = [obs_res.TH; obs_res.TS];
X_est = obs_res.xhat_delta + x_eq;
X_err = X_act - X_est;

labels = {'TH1','TH2','TS1','TS2'};

figure('Name','Observer Validation','Color','w');

subplot(2,1,1);
for i = 1:4
    plot(obs_res.t,X_err(i,:),'LineWidth',1.4); hold on;
end
yline(0,'k:');
grid on;
xlim([0 120]);
xlabel('Time [s]');
ylabel('Estimation error [K]');
title('Observer Error, first 120 s');
legend(labels,'Location','best');

subplot(2,1,2);
plot(obs_res.t,X_act(1,:)-273.15,'b','LineWidth',1.5); hold on;
plot(obs_res.t,X_est(1,:)-273.15,'r--','LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('TH1 [deg C]');
title('Heater 1 (unmeasured): Actual and Estimated');
legend('Actual','Estimated','Location','best');

fprintf('\nObserver initial errors [K] = \n');  disp(X_err(:,1));
fprintf('Observer final errors [K] = \n');      disp(X_err(:,end));


%% 20) LINEAR vs NONLINEAR MODEL CHECK

du = [0.05; 0];
tl = linspace(0,600,601)';

[~,xn] = ode15s(@(tt,x) f_nl(x,u_eq+du,[0;0]),tl,x_eq,simcfg.ode_opts);
y_nl  = xn(:,3:4)-x_eq(3:4)';
y_lin = lsim(ss(A,B,C,D),repmat(du',numel(tl),1),tl);

fprintf('\nMax |linear - nonlinear| sensor deviation [K] = %.3g\n', ...
    max(abs(y_lin-y_nl),[],'all'));

figure('Name','Linearization Check','Color','w');

for k = 1:2
    subplot(2,1,k);
    plot(tl,y_nl(:,k),'b-','LineWidth',1.5); hold on;
    plot(tl,y_lin(:,k),'r--','LineWidth',1.5);
    grid on;
    xlabel('Time [s]');
    ylabel(sprintf('TS%d deviation [K]',k));
    title(sprintf('Sensor %d: u1 step of %.2f W',k,du(1)));
    legend('Nonlinear','Linearized','Location','best');
end


%% 21) EXPORT

assignin('base','A',A);   assignin('base','B',B);
assignin('base','C',C);   assignin('base','D',D);
assignin('base','Kx_ppi',Kx_ppi);  assignin('base','Ki_ppi',Ki_ppi);
assignin('base','K_lqr',K_lqr); assignin('base','N_lqr',N_lqr);
assignin('base','L',L);
assignin('base','x_eq',x_eq);   assignin('base','u_eq',u_eq);
assignin('base','thermal_params',p);
assignin('base','simcfg',simcfg);
assignin('base','res',res);

save('two_heater_4state_ppi_workspace.mat', ...
    'A','B','C','D','Kx_ppi','Ki_ppi','K_lqr','N_lqr','L', ...
    'x_eq','u_eq','p','simcfg','StepPerformance','DisturbancePerformance');

fprintf('\n===== SIMULATION COMPLETED =====\n');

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


function res = run_nonlinear_case_gen(ctrl,L,A,B,C,x_eq,u_eq,config)

    % Simulation state: [x(4); xhat_delta(4); xi(2)]
    % e = x - xhat  ->  xhat_delta(0) = -e(0)  (x starts at equilibrium)

    s0 = [x_eq; -config.observer_init_error; zeros(2,1)];

    res.t = [];
    res.TH = [];
    res.TS = [];
    res.u = [];
    res.ref = [];
    res.xhat_delta = [];
    res.xi = [];

    TS_eq = x_eq(3:4);
    pp = config.plant_p;

    for j = 1:numel(config.breaks)-1

        t0 = config.breaks(j);
        tf = config.breaks(j+1);

        tg = t0:config.dt:tf;
        if tg(end) < tf
            tg = [tg, tf];
        end

        ref = TS_eq + config.ref_steps(:,j);
        d   = config.heat_dist(:,j);

        rhs = @(t,s) closed_loop_rhs_gen(t,s,ctrl,L,A,B,C,x_eq,u_eq, ...
            pp,ref,d,config);

        [tt,ss] = ode45(rhs,tg,s0,config.ode_opts);

        uu = zeros(2,numel(tt));
        r_delta = ref-TS_eq;

        for i = 1:numel(tt)
            xhat_i = ss(i,5:8)';
            xi_i   = ss(i,9:10)';
            u_raw  = u_eq - ctrl.Kx*xhat_i - ctrl.Ki*xi_i + ctrl.N*r_delta;
            uu(:,i) = min(pp.u_max,max(pp.u_min,u_raw));
        end

        if j > 1
            tt = tt(2:end);
            ss = ss(2:end,:);
            uu = uu(:,2:end);
        end

        res.t  = [res.t, tt'];
        res.TH = [res.TH, ss(:,1:2)'];
        res.TS = [res.TS, ss(:,3:4)'];
        res.xhat_delta = [res.xhat_delta, ss(:,5:8)'];
        res.xi = [res.xi, ss(:,9:10)'];
        res.u  = [res.u, uu];
        res.ref = [res.ref, repmat(ref,1,numel(tt))];

        s0 = ss(end,:)';

    end

end


function ds = closed_loop_rhs_gen(t,s,ctrl,L,A,B,C,x_eq,u_eq,p,ref,d,config)

    x          = s(1:4);
    xhat_delta = s(5:8);
    xi         = s(9:10);

    % Deterministic sensor disturbance (smooth for the adaptive solver)
    noise = config.sensor_noise_amp * ...
        [sin(0.37*t)+0.45*sin(1.91*t); ...
         sin(0.41*t+1)+0.45*sin(2.19*t)];

    y = x(3:4)+noise;

    r_delta = ref-x_eq(3:4);
    y_delta = y-x_eq(3:4);

    u_raw = u_eq - ctrl.Kx*xhat_delta - ctrl.Ki*xi + ctrl.N*r_delta;
    u = min(p.u_max,max(p.u_min,u_raw));

    xdot = thermal_rhs4(x,u,d,p);

    xhat_dot = A*xhat_delta + B*(u-u_eq) + L*(y_delta-C*xhat_delta);

    % Integrator with simple anti-windup: freeze a channel while its
    % command is saturated and the integrator would push it further
    xi_dot = r_delta-y_delta;

    du_int = -ctrl.Ki*xi_dot;
    hold_ch = (u_raw > p.u_max & du_int > 0) | ...
              (u_raw < p.u_min & du_int < 0);
    xi_dot(hold_ch) = 0;

    ds = [xdot; xhat_dot; xi_dot];

end


function row = performance_step_row( ...
    res,k,controller,t0,t1,old_ref,new_ref,step_amp)

    t   = res.t(:);
    y   = res.TS(k,:)';
    ref = res.ref(k,:)';

    idx = t>=t0 & t<t1;

    tt = t(idx);
    yy = y(idx);
    rr = ref(idx);

    if isempty(tt)
        settling = NaN;  overshoot = NaN;  iae = NaN;  ise = NaN;
    else
        e = yy-rr;
        band = 0.02*abs(step_amp);
        outside = find(abs(e)>band);

        if isempty(outside)
            settling = 0;
        elseif outside(end)==numel(tt)
            settling = NaN;
        else
            settling = tt(outside(end)+1)-t0;
        end

        overshoot = max(0,max(sign(step_amp)*(yy-new_ref))) / ...
            abs(step_amp)*100;

        iae = trapz(tt,abs(e));
        ise = trapz(tt,e.^2);
    end

    row = table({controller},k,t0,t1,old_ref,new_ref,step_amp, ...
        settling,overshoot,iae,ise, ...
        'VariableNames', ...
        {'Controller','Heater','StepTime_s','WindowEnd_s', ...
        'InitialReference_K','FinalReference_K','StepAmplitude_K', ...
        'SettlingTime_s','Overshoot_pct','IAE_Ks','ISE_K2s'});

end


function T = disturbance_performance_table(allRes,allBase,names,t_dist)

    rows = cell(2*numel(allRes),1);
    c = 0;

    for j = 1:numel(allRes)

        rr = allRes{j};
        bb = allBase{j};
        idx = rr.t>=t_dist;

        for k = 1:2
            c = c+1;
            delta = rr.TS(k,idx)-bb.TS(k,idx);

            rows{c} = table({names{j}},k,t_dist, ...
                max(abs(delta)),delta(end), ...
                'VariableNames', ...
                {'Controller','Heater','DisturbanceStart_s', ...
                'PeakDeviation_K','FinalDeviation_K'});
        end
    end

    T = vertcat(rows{:});

end
