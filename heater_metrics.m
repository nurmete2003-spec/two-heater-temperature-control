%% HEATER_METRICS  Step-response specifications and cost J, PP+I vs LQR
% Part A (Simscape runs): rise time, settling time, overshoot, steady-state error
% Part B (MATLAB nonlinear simulation, full state): cost J of each step transient
%
% Needs:
%   out_ppi.mat, out_lqr.mat              (saved Simscape runs)
%   two_heater_4state_ppi_workspace.mat   (gives x_eq and simcfg)
%   res                                   (in the base workspace: run heater_init, then
%                                          two_heater_4state_control_PPI, which creates it)
%
% Definitions used (change them here if you prefer others):
%   rise time       : time from 10 % to 90 % of the step amplitude
%   settling time   : time after the step after which |error| stays inside 2 % of the amplitude
%   overshoot       : maximum excursion beyond the new reference / amplitude * 100
%   steady-state err: reference - mean(sensor) over the last 50 s of the step window
%   J (per window)  : integral of dx'*Q*dx + du'*R*du over the step window,
%                     dx = x - x_end, du = u - u_end (x_end, u_end = mean of the last 20 s
%                     of that window), Q and R = the LQR design weights.

S  = load('two_heater_4state_ppi_workspace.mat','x_eq','u_eq','simcfg');
Ld = load('out_ppi.mat','out_ppi');
Lq = load('out_lqr.mat','out_lqr');
if ~exist('res','var')
    error(['"res" not found. Run heater_init, then two_heater_4state_control_PPI ' ...
           '(it creates res), then run this script again.']);
end

breaks    = S.simcfg.breaks;        % [0 100 500 900 1300 1700 2100]
ref_steps = S.simcfg.ref_steps;     % 2 x 6, sensor reference deviations [K]
x_eq      = S.x_eq;

u_eq      = S.u_eq;
t_dist    = 1700;

names = {'PP + Integral','LQR'};
runs  = {Ld.out_ppi, Lq.out_lqr};

% LQR design weights (same as section 5 of the main script; change both together)
Qw = diag([0.01 0.01 0.5 0.5]);
Rw = diag([20 20]);

t_tail_ss = 50;     % [s] window for the steady-state error
t_tail_J  = 20;     % [s] window that defines x_end and u_end

%% ---------------- Part A: time-domain specifications (Simscape) ----------------
rows = {};
for i = 1:2
    t  = runs{i}.sim_TS.Time(:);
    TS = local_cols(runs{i}.sim_TS.Data);
    for k = 1:2
        yd = TS(:,k) - x_eq(2+k);                    % sensor deviation from equilibrium [K]
        for j = 2:numel(breaks)-1                    % window j: breaks(j) .. breaks(j+1)
            ref_new = ref_steps(k,j);
            ref_old = ref_steps(k,j-1);
            amp     = ref_new - ref_old;
            if amp == 0, continue; end
            t0 = breaks(j);  t1 = breaks(j+1);

            pre = find(t < t0, 1, 'last');
            y0  = yd(pre);
            idx = t >= t0 & t < t1;
            tt  = t(idx);    yy = yd(idx);
            s   = sign(amp);

            z   = s*(yy - y0)/abs(amp);              % 0 -> 1 during the step
            i10 = find(z >= 0.1, 1, 'first');
            i90 = find(z >= 0.9, 1, 'first');
            if isempty(i10) || isempty(i90)
                rise = NaN;
            else
                rise = tt(i90) - tt(i10);
            end

            e    = yy - ref_new;
            band = 0.02*abs(amp);
            outs = find(abs(e) > band);
            if isempty(outs)
                settle = 0;
            elseif outs(end) == numel(tt)
                settle = NaN;
            else
                settle = tt(outs(end)+1) - t0;
            end

            os  = max(0, max(s*(yy - ref_new)))/abs(amp)*100;
            ess = ref_new - mean(yy(tt >= t1 - t_tail_ss));

            rows(end+1,:) = {names{i}, k, t0, amp, rise, settle, os, ess}; %#ok<SAGROW>
        end
    end
end
TA = cell2table(rows, 'VariableNames', ...
    {'Controller','Sensor','StepTime_s','Amplitude_K','RiseTime_s', ...
     'SettlingTime_s','Overshoot_pct','SteadyStateError_K'});
disp('--- Part A: step-response specifications (Simscape) ---');
disp(TA);
writetable(TA,'simscape_step_specs.csv');

% steady-state error at the end of the run (after the disturbance at 1700 s)
fprintf('\nSteady-state error in the last 100 s (after the disturbance at %d s):\n', t_dist);
for i = 1:2
    t  = runs{i}.sim_TS.Time(:);
    TS = local_cols(runs{i}.sim_TS.Data);
    for k = 1:2
        yd = TS(:,k) - x_eq(2+k);
        ess_end = ref_steps(k,end) - mean(yd(t >= breaks(end)-100));
        fprintf('  %-18s sensor %d: %8.4f K\n', names{i}, k, ess_end);
    end
end

%% ---------------- Part B: cost J (MATLAB nonlinear simulation) ----------------
win = 2:5;                                           % step windows 100, 500, 900, 1300 s
fprintf('\n--- Part B: cost J of the step transients (MATLAB nonlinear simulation) ---\n');
fprintf('%-18s', 'Controller');
for j = win, fprintf('  J(%4d s)', breaks(j)); end
fprintf('  J total   J_x part  J_u part\n');

for i = 1:2
    r = res{i};
    t = r.t(:);
    X = [r.TH; r.TS];                                % 4 x N  [TH1;TH2;TS1;TS2]
    U = r.u;                                         % 2 x N
    Jwin = zeros(1,numel(win));  Jx_tot = 0;  Ju_tot = 0;
    for m = 1:numel(win)
        j   = win(m);
        idx = t >= breaks(j) & t < breaks(j+1);
        tt  = t(idx);   Xw = X(:,idx);   Uw = U(:,idx);
        tail = tt >= breaks(j+1) - t_tail_J;
        xe  = mean(Xw(:,tail),2);
        ue  = mean(Uw(:,tail),2);
        dX  = Xw - xe;
        dU  = Uw - ue;
        Jx  = trapz(tt(:), sum(dX.*(Qw*dX),1).');
        Ju  = trapz(tt(:), sum(dU.*(Rw*dU),1).');
        Jwin(m) = Jx + Ju;
        Jx_tot  = Jx_tot + Jx;
        Ju_tot  = Ju_tot + Ju;
    end
    fprintf('%-18s', names{i});
    fprintf('  %9.3f', Jwin);
    fprintf('  %7.3f  %8.3f  %8.3f\n', sum(Jwin), Jx_tot, Ju_tot);
end
fprintf('\nJ is computed with Q = diag(%s), R = diag(%s).\n', ...
    num2str(diag(Qw).'), num2str(diag(Rw).'));

%% ---------------- Part C: RMSE ----------------
fprintf('\n--- Part C: RMSE ---\n');

% C1) tracking error e = reference - sensor (Simscape), per window and whole run
fprintf('\nC1) Tracking-error RMSE [K] (Simscape):\n');
win_all = 2:numel(breaks)-1;                          % windows 100-500, ..., 1700-2100
fprintf('%-18s %-7s', 'Controller','Sensor');
for j = win_all, fprintf('  %4d-%4d s', breaks(j), breaks(j+1)); end
fprintf('   whole run\n');
for i = 1:2
    t  = runs{i}.sim_TS.Time(:);
    TS = local_cols(runs{i}.sim_TS.Data);
    for k = 1:2
        r_abs = interp1(breaks(1:end-1), ref_steps(k,:)', t, 'previous', 'extrap') + x_eq(2+k);
        e = r_abs - TS(:,k);
        fprintf('%-18s %-7d', names{i}, k);
        for j = win_all
            idx = t >= breaks(j) & t < breaks(j+1);
            fprintf('  %11.4f', sqrt(mean(e(idx).^2)));
        end
        fprintf('   %9.4f\n', sqrt(mean(e.^2)));
    end
end

% C2) RMSE between the Simscape sensor and the MATLAB nonlinear simulation sensor
fprintf('\nC2) RMSE [K] between Simscape and MATLAB nonlinear simulation:\n');
for i = 1:2
    t  = runs{i}.sim_TS.Time(:);
    TS = local_cols(runs{i}.sim_TS.Data);
    for k = 1:2
        ym = interp1(res{i}.t(:), res{i}.TS(k,:).', t, 'linear', 'extrap');
        fprintf('  %-18s sensor %d: %.4f K\n', names{i}, k, sqrt(mean((TS(:,k)-ym).^2)));
    end
end

% C3) RMS of the control effort deviation u - u_eq [W] (Simscape)
fprintf('\nC3) Control-effort RMS, sqrt(mean((u-u_eq)^2)) [W] (Simscape):\n');
for i = 1:2
    ud = local_cols(runs{i}.sim_u.Data);
    for k = 1:2
        fprintf('  %-18s heater %d: %.4f W\n', names{i}, k, sqrt(mean((ud(:,k)-u_eq(k)).^2)));
    end
end

function D = local_cols(Data)
    D = squeeze(Data);
    if size(D,2) ~= 2 && size(D,1) == 2
        D = D';
    end
end
