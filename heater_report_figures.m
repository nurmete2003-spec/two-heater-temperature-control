%% HEATER_REPORT_FIGURES  The three figures for the report, saved as PNG (300 dpi)
% Uses only files you already saved:
%   case_ppi_nom.mat,  case_lqr_nom.mat     (nominal plant, no noise)
%   noise_ppi_0p3.mat, noise_lqr_0p3.mat    (noise sigma = 0.3 K)
%   case_ppi_h130.mat, case_lqr_h130.mat    (ambient convection coefficient x1.3)
% Switch a figure off by setting its flag to false.
show.F1 = true;   % nominal: sensor temperatures and heater powers (2 x 2)
show.F2 = true;   % heater powers under sensor noise
show.F3 = true;   % sensor temperatures under plant mismatch

S = load('two_heater_4state_ppi_workspace.mat','x_eq','simcfg');
breaks = S.simcfg.breaks;  ref_steps = S.simcfg.ref_steps;  x_eq = S.x_eq;
t_dist = 1700;
fs = 9;      % font size [pt]; figures are made 16 cm wide = the text width, insert at 100 % size
if ~isfolder('figures'), mkdir('figures'); end

cb = [0.00 0.30 0.80];     % PP+I
cr = [0.85 0.15 0.15];     % LQR
names = {'PP+I','LQR'};
gray = [0.4 0.4 0.4];

%% F1  nominal: sensor temperatures (top row) and heater powers (bottom row)
if show.F1
    A = local_load('case_ppi_nom.mat');  B = local_load('case_lqr_nom.mat');
    f = figure('Color','w','Units','centimeters','Position',[2 2 16 11.5]);
    tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    title(tl,'Nominal plant, no measurement noise','FontWeight','bold');
    for k = 1:2
        nexttile(k);
        r = local_ref(A.t,k,breaks,ref_steps,x_eq) - 273.15;
        plot(A.t, r, 'k:', 'LineWidth', 1.4); hold on;
        plot(A.t, A.TS(:,k)-273.15, 'Color', cb, 'LineWidth', 1.5);
        plot(B.t, B.TS(:,k)-273.15, 'Color', cr, 'LineWidth', 1.5);
        local_dist(t_dist,gray,k==1);
        grid on; xlabel('Time [s]'); ylabel(sprintf('Sensor %d [°C]',k));
        title(sprintf('(%s) Sensor %d temperature',char('a'+k-1),k),'FontWeight','normal');
        if k == 1, legend('Reference',names{1},names{2},'Location','southeast'); end
    end
    for k = 1:2
        nexttile(2+k);
        stairs(A.t, A.U(:,k), 'Color', cb, 'LineWidth', 1.4); hold on;
        stairs(B.t, B.U(:,k), 'Color', cr, 'LineWidth', 1.4);
        local_dist(t_dist,gray,false);
        grid on; xlabel('Time [s]'); ylabel(sprintf('u_%d [W]',k));
        title(sprintf('(%s) Heater %d power',char('c'+k-1),k),'FontWeight','normal');
    end
    fontsize(f,fs,'points');
    exportgraphics(f,'figures/F1_nominal.png','Resolution',300);
end

%% F2  heater powers under sensor noise (sigma = 0.3 K)
if show.F2
    A = local_load('noise_ppi_0p3.mat');  B = local_load('noise_lqr_0p3.mat');
    f = figure('Color','w','Units','centimeters','Position',[2 2 16 10]);
    tl = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
    title(tl,'Measurement noise, \sigma = 0.3 K: heater powers','FontWeight','bold');
    for k = 1:2
        nexttile;
        stairs(A.t, A.U(:,k), 'Color', cb, 'LineWidth', 0.9); hold on;
        stairs(B.t, B.U(:,k), 'Color', cr, 'LineWidth', 1.2);
        local_dist(t_dist,gray,k==1);
        grid on; xlabel('Time [s]'); ylabel(sprintf('u_%d [W]',k));
        title(sprintf('(%s) Heater %d power',char('a'+k-1),k),'FontWeight','normal');
        if k == 1, legend(names{1},names{2},'Location','northeast'); end
    end
    fontsize(f,fs,'points');
    exportgraphics(f,'figures/F2_noise_control_effort.png','Resolution',300);
end

%% F3  sensor temperatures under plant mismatch (h_amb x1.3)
if show.F3
    A = local_load('case_ppi_h130.mat');  B = local_load('case_lqr_h130.mat');
    f = figure('Color','w','Units','centimeters','Position',[2 2 16 10]);
    tl = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
    title(tl,'Plant mismatch (ambient convection coefficient x1.3): sensor temperatures','FontWeight','bold');
    for k = 1:2
        nexttile;
        r = local_ref(A.t,k,breaks,ref_steps,x_eq) - 273.15;
        plot(A.t, r, 'k:', 'LineWidth', 1.4); hold on;
        plot(A.t, A.TS(:,k)-273.15, 'Color', cb, 'LineWidth', 1.5);
        plot(B.t, B.TS(:,k)-273.15, 'Color', cr, 'LineWidth', 1.5);
        local_dist(t_dist,gray,k==1);
        grid on; xlabel('Time [s]'); ylabel(sprintf('Sensor %d [°C]',k));
        title(sprintf('(%s) Sensor %d temperature',char('a'+k-1),k),'FontWeight','normal');
        if k == 1, legend('Reference',names{1},names{2},'Location','southeast'); end
    end
    fontsize(f,fs,'points');
    exportgraphics(f,'figures/F3_plant_mismatch.png','Resolution',300);
end

fprintf('\nFigures saved in the folder "figures":\n');
fprintf('  F1_nominal.png               nominal plant: (a,b) sensor temperatures, (c,d) heater powers\n');
fprintf('  F2_noise_control_effort.png  sigma = 0.3 K measurement noise: (a,b) heater powers\n');
fprintf('  F3_plant_mismatch.png        ambient convection x1.3: (a,b) sensor temperatures\n');
fprintf('Dotted black = reference, blue = PP+I, red = LQR, dashed gray line = disturbance start (t = %d s).\n', t_dist);

function local_dist(t_dist,gray,withLabel)
    if withLabel
        xline(t_dist,'--','Disturbance','Color',gray,'LabelVerticalAlignment','bottom', ...
            'LabelHorizontalAlignment','left','LabelOrientation','horizontal');
    else
        xline(t_dist,'--','Color',gray);
    end
end

function d = local_load(fname)
    L = load(fname,'out');  o = L.out;
    d.t  = o.sim_TS.Time(:);
    d.TS = local_cols(o.sim_TS.Data);
    d.U  = local_cols(o.sim_u.Data);
end

function r = local_ref(t,k,breaks,ref_steps,x_eq)
    r = interp1(breaks(1:end-1), ref_steps(k,:)', t, 'previous', 'extrap') + x_eq(2+k);
end

function D = local_cols(Data)
    D = squeeze(Data);
    if size(D,2) ~= 2 && size(D,1) == 2
        D = D';
    end
end
