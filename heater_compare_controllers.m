%% HEATER_COMPARE_CONTROLLERS  PP+I vs LQR, both from the Simscape model
% Needs in the current folder:
%   out_ppi.mat, out_lqr.mat   (saved from Simulink runs: out_ppi = out; ...)
%   two_heater_4state_ppi_workspace.mat   (gives x_eq and simcfg)
% It does NOT need heater_init or the main design script, and it does not
% clear the workspace.

S  = load('two_heater_4state_ppi_workspace.mat','x_eq','simcfg');
Ld = load('out_ppi.mat','out_ppi');
Lq = load('out_lqr.mat','out_lqr');

breaks    = S.simcfg.breaks;          % [0 100 500 900 1300 1700 2100]
ref_steps = S.simcfg.ref_steps;       % 2 x 6, sensor reference deviations [K]
t_dist    = 1700;                     % disturbance start [s]

runs  = {Ld.out_ppi, Lq.out_lqr};
names = {'PP + Integral','LQR'};
cols  = {'b','r'};

% sensor and control data of each run, columns = [heater/sensor 1, 2]
R = struct('t',{},'TS',{},'u',{},'ref',{});
for i = 1:2
    o = runs{i};
    R(i).t   = o.sim_TS.Time(:);
    R(i).TS  = local_cols(o.sim_TS.Data);
    R(i).u   = local_cols(o.sim_u.Data);
    r_dev    = interp1(breaks(1:end-1), ref_steps', R(i).t, 'previous', 'extrap');
    R(i).ref = r_dev + S.x_eq(3:4)';          % absolute reference [K]
end

%% Figure 1: sensors and reference
figure('Name','Simscape: PP+I vs LQR sensors','Color','w');
for k = 1:2
    subplot(2,1,k);
    plot(R(1).t, R(1).ref(:,k)-273.15, 'k:', 'LineWidth', 1.3); hold on;
    for i = 1:2
        plot(R(i).t, R(i).TS(:,k)-273.15, cols{i}, 'LineWidth', 1.4);
    end
    xline(t_dist,'--','Disturbance');
    grid on; xlabel('Time [s]'); ylabel(sprintf('TS%d [deg C]',k));
    title(sprintf('Sensor %d',k));
    legend('Reference',names{1},names{2},'Location','best');
end

%% Figure 2: tracking error
figure('Name','Simscape: tracking error','Color','w');
for k = 1:2
    subplot(2,1,k);
    for i = 1:2
        plot(R(i).t, R(i).ref(:,k)-R(i).TS(:,k), cols{i}, 'LineWidth', 1.4); hold on;
    end
    xline(t_dist,'--','Disturbance'); yline(0,'k:');
    grid on; xlabel('Time [s]'); ylabel(sprintf('e%d = ref - TS%d [K]',k,k));
    title(sprintf('Tracking error, sensor %d',k));
    legend(names{1},names{2},'Location','best');
end

%% Figure 3: control effort
figure('Name','Simscape: control effort','Color','w');
for k = 1:2
    subplot(2,1,k);
    for i = 1:2
        stairs(R(i).t, R(i).u(:,k), cols{i}, 'LineWidth', 1.3); hold on;
    end
    yline(0,'k:'); yline(5,'k:'); xline(t_dist,'--','Disturbance');
    grid on; xlabel('Time [s]'); ylabel(sprintf('u%d [W]',k));
    title(sprintf('Heater %d',k));
    legend(names{1},names{2},'Location','best');
end

%% Numbers (printed, nothing is interpreted here)
fprintf('\n%-20s %-8s %-16s %-16s %-14s %-10s\n', ...
    'Controller','Sensor','RMS error [K]','e before dist.','e at the end','max u [W]');
for i = 1:2
    for k = 1:2
        e   = R(i).ref(:,k) - R(i).TS(:,k);
        t   = R(i).t;
        pre = mean(e(t >= t_dist-100 & t < t_dist));      % 1600-1700 s
        fin = mean(e(t >= breaks(end)-100));              % last 100 s
        fprintf('%-20s %-8d %-16.4f %-16.4f %-14.4f %-10.3f\n', ...
            names{i}, k, local_rmse(t, e, 0, breaks(end)), pre, fin, max(R(i).u(:,k)));
    end
end
fprintf('\n(e before dist. = mean error in 1600-1700 s, e at the end = mean error in the last 100 s)\n');

%% RMSE comparison of the tracking error e = ref - TS (time-weighted)
% The Simscape solver is variable-step, so the samples are not evenly
% spaced. RMSE is therefore computed as sqrt( integral(e^2 dt) / T ),
% which weights every second equally.

win_names = {'Whole run (0-2100 s)', ...
             'Before disturbance (0-1700 s)', ...
             'After disturbance (1700-2100 s)'};
win_lims  = [0      breaks(end);
             0      t_dist;
             t_dist breaks(end)];

step_lims = [breaks(2:end-2)', breaks(3:end-1)'];   % [100 500; 500 900; 900 1300; 1300 1700]

M  = nan(2, 2, size(win_lims,1));    % controller x sensor x window
SW = nan(2, 2, size(step_lims,1));   % controller x sensor x step window
rows = {};

for i = 1:2
    t = R(i).t;
    for k = 1:2
        e = R(i).ref(:,k) - R(i).TS(:,k);
        for w = 1:size(win_lims,1)
            M(i,k,w) = local_rmse(t, e, win_lims(w,1), win_lims(w,2));
            rows(end+1,:) = {names{i}, k, win_names{w}, M(i,k,w)}; %#ok<SAGROW>
        end
        for w = 1:size(step_lims,1)
            SW(i,k,w) = local_rmse(t, e, step_lims(w,1), step_lims(w,2));
            rows(end+1,:) = {names{i}, k, ...
                sprintf('Step window %d-%d s', step_lims(w,1), step_lims(w,2)), SW(i,k,w)}; %#ok<SAGROW>
        end
    end
end

RMSE_table = cell2table(rows, 'VariableNames', {'Controller','Sensor','Window','RMSE_K'});
writetable(RMSE_table, 'simscape_rmse.csv');

fprintf('\n===== RMSE of the tracking error e = ref - TS [K] (Simscape, time-weighted) =====\n');
fprintf('%-34s %-24s %-24s\n', 'Window', 'PP+I   S1 / S2', 'LQR    S1 / S2');
for w = 1:size(win_lims,1)
    fprintf('%-34s %8.4f / %-13.4f %8.4f / %-13.4f\n', win_names{w}, ...
        M(1,1,w), M(1,2,w), M(2,1,w), M(2,2,w));
end
fprintf('\nPer reference-step window:\n');
for w = 1:size(step_lims,1)
    fprintf('%-34s %8.4f / %-13.4f %8.4f / %-13.4f\n', ...
        sprintf('%d-%d s', step_lims(w,1), step_lims(w,2)), ...
        SW(1,1,w), SW(1,2,w), SW(2,1,w), SW(2,2,w));
end
fprintf('\n(saved to simscape_rmse.csv)\n');

%% Figure 4: RMSE before and after the disturbance
figure('Name','Simscape: RMSE comparison','Color','w');
for k = 1:2
    subplot(1,2,k);
    vals = [squeeze(M(:,k,2))'; squeeze(M(:,k,3))'];   % rows: before / after, cols: PP+I / LQR
    b = bar(vals);
    b(1).FaceColor = [0 0 1];
    b(2).FaceColor = [1 0 0];
    set(gca, 'XTickLabel', {'Before dist.','After dist.'});
    ylabel('RMSE [K]');
    title(sprintf('Sensor %d', k));
    legend(names{1}, names{2}, 'Location', 'best');
    grid on;
end

function r = local_rmse(t, e, t0, t1)
    % time-weighted RMSE of e over t0 <= t <= t1
    idx = t >= t0 & t <= t1;
    tt  = t(idx);
    ee  = e(idx);
    if numel(tt) < 2 || tt(end) <= tt(1)
        r = NaN;
    else
        r = sqrt(trapz(tt, ee.^2) / (tt(end) - tt(1)));
    end
end

function D = local_cols(Data)
    D = squeeze(Data);
    if size(D,2) ~= 2 && size(D,1) == 2
        D = D';
    end
end