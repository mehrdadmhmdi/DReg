# Benchmark: DReg 0.2.0 against the published results

Generated 2026-12-03 12:02

## Simulation, registration accuracy (held-out test subjects)

| Scenario | Reps | Recorded RMSE | Calibrated RMSE (paper) | rho (paper) | Bias (paper) | Boundary (paper) |
|---|---|---|---|---|---|---|
| No error | 5 | 0.00 | 0.55 (0.55) | - (-) | 0.00 (0.01) | 0.0% (0.0%) |
| Mean, moderate | 5 | 5.97 | 1.00 (0.87) | 0.988 (0.991) | 0.14 (0.08) | 0.0% (0.1%) |
| Mean, severe | 5 | 12.20 | 2.78 (2.36) | 0.973 (0.982) | -0.18 (-0.02) | 1.5% (1.2%) |
| Distribution, severe | 5 | 11.90 | 2.52 (2.74) | 0.979 (0.975) | -0.14 (-0.03) | 1.2% (1.1%) |
| Weak signal | 5 | 11.87 | 11.87 (12.13) | 0.023 (0.001) | 0.19 (0.08) | 0.0% (0.0%) |

## Simulation, prediction (IBS lower is better, mean AUC higher is better)

| Scenario | Method | Reps | IBS rerun (SE) | IBS paper | AUC rerun (SE) | AUC paper |
|---|---|---|---|---|---|---|
| No error | DReg (Gaussian) | 5 | 0.0729 (0.0021) | 0.0723 | 0.868 (0.002) | 0.865 |
| No error | Recorded-age Cox | 5 | 0.0850 (0.0021) | 0.0840 | 0.807 (0.006) | 0.815 |
| No error | Oracle (latent-age) Cox | 5 | 0.0850 (0.0021) | 0.0840 | 0.807 (0.006) | 0.815 |
| Mean, moderate | DReg (Gaussian) | 5 | 0.0773 (0.0016) | 0.0757 | 0.852 (0.006) | 0.854 |
| Mean, moderate | Recorded-age Cox | 5 | 0.1270 (0.0018) | 0.1255 | 0.594 (0.007) | 0.599 |
| Mean, moderate | Oracle (latent-age) Cox | 5 | 0.0841 (0.0027) | 0.0837 | 0.818 (0.007) | 0.815 |
| Mean, severe | DReg (Gaussian) | 5 | 0.0899 (0.0055) | 0.0838 | 0.793 (0.029) | 0.827 |
| Mean, severe | Recorded-age Cox | 5 | 0.1334 (0.0036) | 0.1337 | 0.560 (0.009) | 0.559 |
| Mean, severe | Oracle (latent-age) Cox | 5 | 0.0830 (0.0019) | 0.0835 | 0.825 (0.009) | 0.819 |
| Distribution, severe | DReg (Gaussian) | 5 | 0.0850 (0.0015) | 0.0903 | 0.795 (0.011) | 0.770 |
| Distribution, severe | Recorded-age Cox | 5 | 0.1325 (0.0021) | 0.1337 | 0.559 (0.006) | 0.551 |
| Distribution, severe | Oracle (latent-age) Cox | 5 | 0.0820 (0.0010) | 0.0843 | 0.817 (0.004) | 0.814 |
| Weak signal | DReg (Gaussian) | 5 | 0.1289 (0.0022) | 0.1300 | 0.619 (0.014) | 0.645 |
| Weak signal | Recorded-age Cox | 5 | 0.1316 (0.0018) | 0.1334 | 0.535 (0.017) | 0.554 |
| Weak signal | Oracle (latent-age) Cox | 5 | 0.0829 (0.0026) | 0.0834 | 0.815 (0.007) | 0.811 |

Same-seed check against `example/results/outputs-confirmatory-50rep/raw`: over 25 scenario-replicates, the largest absolute difference is 0.0e+00 in test calibrated RMSE, 0.0e+00 in mean AUC and 0.0e+00 in IBS (all three methods).
Differences from the paper columns therefore reflect which replicates were rerun.
Published DReg (Gaussian) AUC over the same replicates: No error 0.868, Mean, moderate 0.852, Mean, severe 0.793, Distribution, severe 0.795, Weak signal 0.619.

![simulation](benchmark_simulation.png)

## MACS, IPCW AUC by landmark (mean over horizons 1, 2, 3, 5 years)

| Method | Landmark | AUC paper table | AUC published run | AUC rerun | Difference |
|---|---|---|---|---|---|
| Cox-Recorded | 1 | 0.439 | 0.439 | 0.439 | 0.000 |
| Cox-Recorded | 2 | 0.472 | 0.472 | 0.472 | 0.000 |
| Cox-Recorded | 3 | 0.496 | 0.496 | 0.496 | 0.000 |
| Cox-Recorded | 5 | 0.545 | 0.545 | 0.545 | 0.000 |
| Cox-Recorded-SameFeature | 1 | - | 0.614 | 0.614 | 0.000 |
| Cox-Recorded-SameFeature | 2 | - | 0.738 | 0.738 | 0.000 |
| Cox-Recorded-SameFeature | 3 | - | 0.774 | 0.774 | 0.000 |
| Cox-Recorded-SameFeature | 5 | - | 0.771 | 0.771 | 0.000 |
| MMLM-Recorded | 1 | 0.671 | 0.671 | 0.671 | 0.000 |
| MMLM-Recorded | 2 | 0.756 | 0.756 | 0.756 | 0.000 |
| MMLM-Recorded | 3 | 0.775 | 0.775 | 0.775 | 0.000 |
| MMLM-Recorded | 5 | 0.797 | 0.797 | 0.797 | 0.000 |
| SILK-Cox | 1 | 0.606 | 0.606 | 0.619 | 0.013 |
| SILK-Cox | 2 | 0.741 | 0.741 | 0.732 | -0.009 |
| SILK-Cox | 3 | 0.768 | 0.768 | 0.771 | 0.003 |
| SILK-Cox | 5 | 0.768 | 0.768 | 0.765 | -0.003 |

![macs](benchmark_macs.png)

