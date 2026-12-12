# Two-heater temperature control (EEE 4525)

## Files
| File | Purpose |
|---|---|
| `two_heater_4state_plant.m` | Nonlinear 4-state plant, equilibrium, linearization, controllability/observability |
| `two_heater_4state_control_PPI.m` | Design of PP+I, LQR and the observer; MATLAB nonlinear simulation; writes `two_heater_4state_ppi_workspace.mat` |
| `heater.slx` | Simulink/Simscape model (Foundation Thermal plant, discrete controller in the `hctrl` block, `ref_dist` block) |
| `heater_init.m` | Parameters for the Simscape blocks, discrete model and observer, realism settings (`sigma_n`, `k_h_amb`) |
| `heater_compare.m` | Simscape vs MATLAB nonlinear simulation (one run) |
| `heater_compare_controllers.m` | PP+I vs LQR from two saved Simscape runs |
| `heater_metrics.m` | Step specifications, cost J, RMSE |
| `heater_noise_compare.m` | PP+I vs LQR under measurement noise |
| `heater_case_compare.m` | PP+I vs LQR for plant-mismatch cases |
| `heater_report_figures.m`, `heater_report_tables.m` | Figures and tables used in the report |
| `run_report.m` | One command that produces all report figures and tables from the saved Simscape results (Simulink not needed) |

## Quick start (reproduce the report figures and tables)
Put the saved results (`case_*_nom.mat`, `noise_*_0p3.mat`, `case_*_h130.mat`) in this folder and run `run_report`.

## Run order (to regenerate the Simscape results)
1. `two_heater_4state_control_PPI` (once; creates the `.mat` file and `res`).
2. Set `ctrl_sel` in the `hctrl` block (line 4: `1` = PP+I, `2` = LQR; line 29 must stay `if ctrl_sel == 1`).
3. `heater_init` (clears the workspace; edit `sigma_n` / `k_h_amb` in it for the noise and mismatch tests).
4. Run the model `heater` (Stop time 2100 s), then `heater_compare` or save `out`:
   `save('case_ppi_nom.mat','out')` etc. (file names as described in each compare script).
5. `heater_metrics`, `heater_noise_compare`, `heater_case_compare`, `heater_report_figures`, `heater_report_tables`.

## Notes
- Sampling: Ts = 0.1 s (10 Hz) for the controller and the observer.
- The nominal MATLAB simulation uses `simcfg.sensor_noise_amp = 0` and `simcfg.observer_init_error = zeros(4,1)`; the noise and mismatch tests are done only in Simscape.
