%% HEATER_COMPARE  Compare Simscape results with the MATLAB nonlinear simulation
% Needs in the base workspace:
%   res        (cell, created by two_heater_4state_control_PPI via assignin)
%   ctrl_sel   (1 = PP+I, 2 = LQR; set by heater_init.m)
%   sim_TS, sim_u  (To Workspace blocks, Format = Timeseries)
%     sim_TS = [TS1 TS2] in K, sim_u = [u1 u2] in W

if exist('out','var')
    TSs = out.sim_TS;   us = out.sim_u;
else
    TSs = sim_TS;       us = sim_u;
end

ref = res{ctrl_sel};
names = {'PP + Integral','LQR'};

TSd = local_cols(TSs.Data);
ud  = local_cols(us.Data);

figure('Name','Simscape vs MATLAB: sensors','Color','w');
for k = 1:2
    subplot(2,1,k);
    plot(ref.t,ref.TS(k,:)-273.15,'b-','LineWidth',1.5); hold on;
    plot(TSs.Time,TSd(:,k)-273.15,'r--','LineWidth',1.5);
    plot(ref.t,ref.ref(k,:)-273.15,'k:','LineWidth',1.2);
    grid on;
    xlabel('Time [s]');
    ylabel(sprintf('TS%d [deg C]',k));
    title(sprintf('Sensor %d (%s)',k,names{ctrl_sel}));
    legend('MATLAB nonlinear','Simscape','Reference','Location','best');
end

figure('Name','Simscape vs MATLAB: control effort','Color','w');
for k = 1:2
    subplot(2,1,k);
    plot(ref.t,ref.u(k,:),'b-','LineWidth',1.5); hold on;
    stairs(us.Time,ud(:,k),'r--','LineWidth',1.2);
    yline(0,'k:'); yline(5,'k:');
    grid on;
    xlabel('Time [s]');
    ylabel(sprintf('u%d [W]',k));
    title(sprintf('Heater %d: control effort',k));
    legend('MATLAB (continuous)','Simulink (Ts sampled)','Location','best');
end

t_s = TSs.Time(:);
for k = 1:2
    y_m = interp1(ref.t,ref.TS(k,:),t_s,'linear','extrap');
    err = TSd(:,k) - y_m(:);
    % time-weighted RMS (the Simscape solver is variable-step)
    rms_tw = sqrt(trapz(t_s, err.^2) / (t_s(end) - t_s(1)));
    fprintf('Sensor %d: max |error| = %.4f K, RMS error = %.4f K\n', ...
        k, max(abs(err)), rms_tw);
end

function D = local_cols(Data)
    D = squeeze(Data);
    if size(D,2) ~= 2 && size(D,1) == 2
        D = D';
    end
end