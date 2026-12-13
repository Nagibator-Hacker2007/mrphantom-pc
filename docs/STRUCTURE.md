# Repository structure

| path | what it is |
|---|---|
| `mrphantom_qc/metrics.py` | Python implementation, v0.3 (ROI >= 85 %, far-background SNR, channel count, U, defect score, warnings) |
| `tests/` | 11 pytest tests for the Python code (`pytest`) |
| `julia/gost_core.jl` | Julia implementation, standard library only; same algorithm as Python, checked against it |
| `julia/test_gost_core.jl` | 21 Julia tests (`julia julia/test_gost_core.jl`) |
| `julia/GOST_metrics_pluto.jl` | Pluto notebook: metrics for a folder of phantom files, JSON report |
| `julia/Phantom_Simulator_pluto.jl` | Pluto notebook: KomaMRI simulation and metrics vs target SNR |
| `julia/Export_noisefree_pluto.jl`, `julia/export_noisefree.jl` | export of noise-free KomaMRI images to CSV |
| `examples/` | scripts that reproduce the tables and figures of the article |
| `results/` | CSV tables and PNG figures produced by the scripts |
| `data/` | small phantoms and exports; see `data/DATA.md` |
| `tools/anonymize_dicom.py` | DICOM anonymisation for real scans (keep them out of git) |
| `docs/` | this file and `GITHUB_PUSH.md` |

Standard: GOST R 59092-2020, clauses 7.1.1.4 (SNR from two scans), 7.1.3.4 (SNR from background), 7.2.1.4 (non-uniformity U).
PIU is not defined in the standard and is reported separately.
Validity: U and PIU are meaningful only for homogeneous phantoms; for patient images only background noise behaviour can be examined.
