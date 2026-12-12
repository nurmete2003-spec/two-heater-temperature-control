%% RUN_REPORT  One command: report figures (PNG) and tables (CSV) from the saved results
% Needs, in the same folder as this file:
%   two_heater_4state_ppi_workspace.mat   (created by two_heater_4state_control_PPI.m;
%                                          it is created here automatically if missing)
%   case_ppi_nom.mat,  case_lqr_nom.mat    nominal Simscape runs
%   noise_ppi_0p3.mat, noise_lqr_0p3.mat   measurement noise, sigma = 0.3 K
%   case_ppi_h130.mat, case_lqr_h130.mat   plant mismatch, ambient convection x1.3
% These six files are the saved outputs (out) of the Simscape model 'heater'
% (see README.md, steps 2-4). Simulink is NOT needed to run this script.
clear; clc; close all;
cd(fileparts(mfilename('fullpath')));

if ~isfile('two_heater_4state_ppi_workspace.mat')
    fprintf('Design file not found, running two_heater_4state_control_PPI ...\n');
    two_heater_4state_control_PPI;
    close all;                       % only the .mat file is needed here
end

need = {'case_ppi_nom.mat','case_lqr_nom.mat', ...
        'noise_ppi_0p3.mat','noise_lqr_0p3.mat', ...
        'case_ppi_h130.mat','case_lqr_h130.mat'};
missing = need(~cellfun(@isfile, need));
if ~isempty(missing)
    error('run_report:missing', ...
        ['Saved Simscape results are missing: %s\n' ...
         'Create them as described in README.md (steps 2-4).'], strjoin(missing, ', '));
end

heater_report_figures;     % figures/F1..F3 (300 dpi PNG)
heater_report_tables;      % Table 1 (RMSE) and Table 2 (poles), table_rmse.csv

fprintf('\nDone. Figures are in the "figures" folder, tables are printed above.\n');
