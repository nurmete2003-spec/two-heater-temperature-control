# Two-heater temperature control (EEE 4525)

MATLAB and Simulink/Simscape code for the EEE 4525 Control System Design report
"Two-Heater Temperature Control System": four-state nonlinear model, linearization,
full-order Luenberger observer, pole placement with integral action (PP+I) and LQR
with a DC precompensator, validated in a Simscape Foundation Thermal model.

**Author:** Ayşe Nur Mete · **Course:** EEE 4525 Control System Design · **Lecturer:** Res. Assist. Ali Can Erüst

**Report:** [PDF](report/Two-Heater_Control_System_Report.pdf) · [Word](report/Two-Heater_Control_System_Report.docx)

## Key results
| | PP+I | LQR |
|---|---|---|
| Rise time (10–90%) | 78–81 s | 53–59 s |
| Steady-state error after the input disturbance (sensor 1 / 2) | ≈ 0 / ≈ 0 K | −0.62 / +0.24 K |
| Tracking RMSE, whole run (sensor 1 / 2) | 0.651 / 0.547 K | 0.532 / 0.421 K |
| Std of heater power with sensor noise σ = 0.3 K (heater 1 / 2) | 0.052 / 0.057 W | 0.019 / 0.019 W |
| Tracking RMSE with 30% plant–model mismatch (sensor 1 / 2) | 0.659 / 0.551 K | 0.892 / 0.706 K |

LQR is faster, while PP+I removes the steady-state error caused by constant disturbances and
model mismatch. Sensor noise barely changes the tracking RMSE, but PP+I, with its larger
feedback gains, passes about three times more noise into the heater power.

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
| `report/` | The project report (PDF and Word) |
| `figures/` | Report figures F1–F3 produced by `run_report.m` |

## Saved Simscape results
| File | Case | Report |
|---|---|---|
| `case_ppi_nom.mat`, `case_lqr_nom.mat` | Nominal plant, no noise | Figure 2, Table 5 |
| `noise_ppi_0p1.mat`, `noise_lqr_0p1.mat` | Measurement noise, sigma = 0.1 K | Table 5 |
| `noise_ppi_0p3.mat`, `noise_lqr_0p3.mat` | Measurement noise, sigma = 0.3 K | Figure 3, Table 5 |
| `noise_ppi_0.mat`, `noise_lqr_0.mat` | sigma = 0 reference for `heater_noise_compare.m` (same as nominal) | - |
| `case_ppi_h130.mat`, `case_lqr_h130.mat` | Plant mismatch: ambient convection coefficient x1.3 | Figure 4, Table 5 |

Each file holds the Simscape output `out`. Noise is zero-mean Gaussian, variance `sigma_n^2`,
sample time 0.1 s, seed [11 22] (same for both controllers), added to the sampled sensor
signals before the controller. RMSE is computed from the true (noise-free) sensor temperatures.

## Quick start (reproduce the report figures and tables)
Run `run_report` in this folder. Figures are written to `figures/`, the RMSE table to `table_rmse.csv`.

## Run order (to regenerate the Simscape results)
1. `two_heater_4state_control_PPI` (once; creates the `.mat` file and `res`).
2. Set `ctrl_sel` in the `hctrl` block (line 4: `1` = PP+I, `2` = LQR; line 29 must stay `if ctrl_sel == 1`).
3. `heater_init` (clears the workspace; edit `sigma_n` / `k_h_amb` in it for the noise and mismatch tests).
4. Run the model `heater` (Stop time 2100 s), then `heater_compare` or save `out`:
   `save('case_ppi_nom.mat','out')` etc. (file names as described in each compare script).
5. `heater_metrics`, `heater_noise_compare`, `heater_case_compare`, `heater_report_figures`, `heater_report_tables`.

## Notes
- Gains are designed in continuous time. The Simscape controller runs at Ts = 0.1 s (10 Hz) with a
  discrete observer (poles at exp(p*Ts)) and a forward-Euler integrator; the MATLAB nonlinear
  simulation runs the same control laws in continuous time.
- The nominal MATLAB simulation uses `simcfg.sensor_noise_amp = 0` and `simcfg.observer_init_error = zeros(4,1)`;
  the noise and mismatch tests are done only in Simscape.
