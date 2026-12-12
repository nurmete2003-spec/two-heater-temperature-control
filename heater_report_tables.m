%% HEATER_REPORT_TABLES  The two tables for the report (printed and saved as CSV)
% Table 1: RMSE of the tracking error (true sensor temperature) for three conditions
% Table 2: pole locations (open loop, PP+I, LQR, observer)
% Uses the saved files only:
%   case_<ppi|lqr>_nom.mat, noise_<ppi|lqr>_0p3.mat, case_<ppi|lqr>_h130.mat
%   two_heater_4state_ppi_workspace.mat

P = load('two_heater_4state_ppi_workspace.mat', ...
    'x_eq','simcfg','A','B','C','Kx_ppi','Ki_ppi','K_lqr','L');
breaks = P.simcfg.breaks;  ref_steps = P.simcfg.ref_steps;  x_eq = P.x_eq;

%% Table 1: RMSE [K]
conds = {'Nominal','Noise, sigma = 0.3 K','Plant mismatch (h_amb x1.3)'};
files = {'case_%s_nom.mat','noise_%s_0p3.mat','case_%s_h130.mat'};
ctrls = {'ppi','lqr'};  names = {'PP+I','LQR'};

rows = {};
for s = 1:numel(conds)
    for c = 1:2
        L  = load(sprintf(files{s},ctrls{c}),'out');
        t  = L.out.sim_TS.Time(:);
        TS = local_cols(L.out.sim_TS.Data);
        rm = zeros(1,2);  rm_post = zeros(1,2);
        for k = 1:2
            r = interp1(breaks(1:end-1), ref_steps(k,:)', t, 'previous', 'extrap') + x_eq(2+k);
            e = r - TS(:,k);
            rm(k)      = sqrt(mean(e.^2));
            rm_post(k) = sqrt(mean(e(t >= 1700).^2));
        end
        rows(end+1,:) = {conds{s}, names{c}, rm(1), rm(2), rm_post(1), rm_post(2)}; %#ok<AGROW>
    end
end
T1 = cell2table(rows,'VariableNames', ...
    {'Condition','Controller','RMSE_S1_K','RMSE_S2_K','RMSE_S1_after_dist_K','RMSE_S2_after_dist_K'});
disp('--- Table 1: tracking-error RMSE (whole run, and after the disturbance at 1700 s) ---');
disp(T1);
writetable(T1,'table_rmse.csv');

%% Table 2: poles
Ts   = 0.1;
A = P.A;  B = P.B;  C = P.C;
Aaug = [A - B*P.Kx_ppi, -B*P.Ki_ppi; -C, zeros(2)];
sets  = {eig(A), eig(Aaug), eig(A - B*P.K_lqr), eig(A - P.L*C)};
labels = {'Open loop','PP+I (augmented, 6 states)','LQR','Observer (A - L C)'};

fprintf('\n--- Table 2: poles [1/s] and |z| = exp(Re(s)*Ts) for Ts = %.1f s ---\n', Ts);
for i = 1:numel(sets)
    p = sort(sets{i},'descend');                % least negative first
    fprintf('%s\n', labels{i});
    for j = 1:numel(p)
        fprintf('    s = %8.4f %+8.4fi     |z| = %.4f\n', real(p(j)), imag(p(j)), exp(real(p(j))*Ts));
    end
end

function D = local_cols(Data)
    D = squeeze(Data);
    if size(D,2) ~= 2 && size(D,1) == 2
        D = D';
    end
end
