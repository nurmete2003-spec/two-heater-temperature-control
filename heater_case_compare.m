%% HEATER_CASE_COMPARE  PP+I vs LQR for plant-mismatch cases (Simscape)
% Each case is one Simulink run per controller, saved with this file name rule:
%   case_<ppi|lqr>_<tag>.mat      (the saved variable is 'out')
% Example:
%   case_ppi_nom.mat, case_lqr_nom.mat      (nominal plant, reference case)
%   case_ppi_h130.mat, case_lqr_h130.mat    (e.g. ambient convection coefficient x1.3)
%
% Edit the list below to the tags you actually ran.
tags = {'nom','h130'};

S = load('two_heater_4state_ppi_workspace.mat','x_eq','simcfg');
breaks    = S.simcfg.breaks;
ref_steps = S.simcfg.ref_steps;
x_eq      = S.x_eq;
t_dist    = 1700;

ctrls = {'ppi','lqr'};
names = {'PP + Integral','LQR'};
D = cell(2,numel(tags));

fprintf('\n%-14s %-8s %-7s %-12s %-14s %-18s %-16s\n', ...
    'Controller','Case','Sensor','RMSE all [K]','RMSE 100-1700','e 1600-1700 [K]','e last 100 s [K]');

for c = 1:2
    for s = 1:numel(tags)
        f = sprintf('case_%s_%s.mat', ctrls{c}, tags{s});
        if ~isfile(f)
            warning('File not found, skipped: %s', f);
            continue;
        end
        L  = load(f,'out');
        o  = L.out;
        t  = o.sim_TS.Time(:);
        TS = local_cols(o.sim_TS.Data);
        U  = local_cols(o.sim_u.Data);
        D{c,s}.t = t; D{c,s}.TS = TS; D{c,s}.U = U; D{c,s}.ref = zeros(numel(t),2);

        for k = 1:2
            r_abs = interp1(breaks(1:end-1), ref_steps(k,:)', t, 'previous', 'extrap') + x_eq(2+k);
            D{c,s}.ref(:,k) = r_abs;
            e   = r_abs - TS(:,k);
            pre = t >= 100 & t < t_dist;
            w1  = t >= t_dist-100 & t < t_dist;
            w2  = t >= breaks(end)-100;
            fprintf('%-14s %-8s %-7d %-12.4f %-14.4f %-18.4f %-16.4f\n', ...
                names{c}, tags{s}, k, sqrt(mean(e.^2)), sqrt(mean(e(pre).^2)), ...
                mean(e(w1)), mean(e(w2)));
        end
    end
end
fprintf('\n(e = reference - sensor; "e 1600-1700" is before the disturbance, "e last 100 s" is after it)\n');

%% Figures for the last case that exists for both controllers
sl = find(~cellfun('isempty',D(1,:)) & ~cellfun('isempty',D(2,:)), 1, 'last');
if ~isempty(sl)
    cols = {'b','r'};
    figure('Name','Case: sensor temperature','Color','w');
    for k = 1:2
        subplot(2,1,k);
        plot(D{1,sl}.t, D{1,sl}.ref(:,k)-273.15, 'k:', 'LineWidth', 1.3); hold on;
        for c = 1:2
            plot(D{c,sl}.t, D{c,sl}.TS(:,k)-273.15, cols{c}, 'LineWidth', 1.2);
        end
        xline(t_dist,'--','Disturbance'); grid on;
        xlabel('Time [s]'); ylabel(sprintf('TS%d [deg C]',k));
        title(sprintf('Sensor %d, case: %s',k,tags{sl}));
        legend('Reference',names{1},names{2},'Location','best');
    end
    figure('Name','Case: control effort','Color','w');
    for k = 1:2
        subplot(2,1,k);
        for c = 1:2
            stairs(D{c,sl}.t, D{c,sl}.U(:,k), cols{c}, 'LineWidth', 1.0); hold on;
        end
        yline(0,'k:'); yline(5,'k:'); xline(t_dist,'--','Disturbance'); grid on;
        xlabel('Time [s]'); ylabel(sprintf('u%d [W]',k));
        title(sprintf('Heater %d power, case: %s',k,tags{sl}));
        legend(names{1},names{2},'Location','best');
    end
end

function D = local_cols(Data)
    D = squeeze(Data);
    if size(D,2) ~= 2 && size(D,1) == 2
        D = D';
    end
end
