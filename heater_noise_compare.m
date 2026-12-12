%% HEATER_NOISE_COMPARE  PP+I vs LQR under sensor measurement noise (Simscape)
% Each Simulink run must be saved right after it finishes, with the noise level
% (standard deviation in K) written in the file name:
%
%   sigma_n = 0.1;   % (set in heater_init, run the model, then:)
%   save('noise_ppi_0p1.mat','out');     % PP+I run
%   save('noise_lqr_0p1.mat','out');     % LQR run
%
% File name rule: noise_<ppi|lqr>_<sigma with the dot written as p>.mat
%   sigma = 0 -> noise_ppi_0.mat     sigma = 0.1 -> noise_ppi_0p1.mat
%   sigma = 0.05 -> noise_ppi_0p05.mat
%
% Edit the list below to the sigma values you actually ran.
sigmas = [0 0.1 0.3];

S = load('two_heater_4state_ppi_workspace.mat','x_eq','simcfg');
breaks    = S.simcfg.breaks;
ref_steps = S.simcfg.ref_steps;
x_eq      = S.x_eq;
t_dist    = 1700;

ctrls = {'ppi','lqr'};
names = {'PP + Integral','LQR'};
D = cell(2,numel(sigmas));

fprintf('\n%-16s %-8s %-7s %-12s %-12s %-12s %-12s %-10s\n', ...
    'Controller','sigma[K]','Sensor','RMSE all [K]','RMSE 100-1700','RMSE 1700-2100', ...
    'u std 1600-1700 [W]','saturated [%]');

for c = 1:2
    for s = 1:numel(sigmas)
        tag = strrep(sprintf('%g',sigmas(s)),'.','p');
        f   = sprintf('noise_%s_%s.mat', ctrls{c}, tag);
        if ~isfile(f)
            warning('File not found, skipped: %s', f);
            continue;
        end
        L  = load(f,'out');
        o  = L.out;
        t  = o.sim_TS.Time(:);
        TS = local_cols(o.sim_TS.Data);     % true sensor temperatures (before the noise)
        U  = local_cols(o.sim_u.Data);      % applied heater power

        D{c,s}.t = t;  D{c,s}.TS = TS;  D{c,s}.U = U;
        D{c,s}.ref = zeros(numel(t),2);

        for k = 1:2
            r_abs = interp1(breaks(1:end-1), ref_steps(k,:)', t, 'previous', 'extrap') ...
                    + x_eq(2+k);
            D{c,s}.ref(:,k) = r_abs;
            e = r_abs - TS(:,k);
            pre  = t >= 100    & t < t_dist;
            post = t >= t_dist;
            win  = t >= t_dist-100 & t < t_dist;
            sat  = mean(U(:,k) <= 0 | U(:,k) >= 5)*100;
            fprintf('%-16s %-8g %-7d %-12.4f %-13.4f %-14.4f %-19.4f %-10.2f\n', ...
                names{c}, sigmas(s), k, sqrt(mean(e.^2)), ...
                sqrt(mean(e(pre).^2)), sqrt(mean(e(post).^2)), ...
                std(U(win,k)), sat);
        end
    end
end

%% Figures for the largest noise level that was run for both controllers
sl = find(~cellfun('isempty',D(1,:)) & ~cellfun('isempty',D(2,:)), 1, 'last');
if ~isempty(sl)
    cols = {'b','r'};
    figure('Name','Noise: true sensor temperature','Color','w');
    for k = 1:2
        subplot(2,1,k);
        plot(D{1,sl}.t, D{1,sl}.ref(:,k)-273.15, 'k:', 'LineWidth', 1.3); hold on;
        for c = 1:2
            plot(D{c,sl}.t, D{c,sl}.TS(:,k)-273.15, cols{c}, 'LineWidth', 1.0);
        end
        xline(t_dist,'--','Disturbance'); grid on;
        xlabel('Time [s]'); ylabel(sprintf('TS%d [deg C]',k));
        title(sprintf('True sensor %d, noise sigma = %g K',k,sigmas(sl)));
        legend('Reference',names{1},names{2},'Location','best');
    end

    figure('Name','Noise: control effort','Color','w');
    for k = 1:2
        subplot(2,1,k);
        for c = 1:2
            stairs(D{c,sl}.t, D{c,sl}.U(:,k), cols{c}, 'LineWidth', 0.9); hold on;
        end
        yline(0,'k:'); yline(5,'k:'); xline(t_dist,'--','Disturbance'); grid on;
        xlabel('Time [s]'); ylabel(sprintf('u%d [W]',k));
        title(sprintf('Heater %d power, noise sigma = %g K',k,sigmas(sl)));
        legend(names{1},names{2},'Location','best');
    end
end

function D = local_cols(Data)
    D = squeeze(Data);
    if size(D,2) ~= 2 && size(D,1) == 2
        D = D';
    end
end
