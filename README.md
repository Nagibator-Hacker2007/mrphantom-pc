# mrphantom-qc

[English](README.md) | [Русский](README.ru.md)

Python library and reproducible experiments for **image-quality metrics of MRI phantom images**
following the test methods of the Russian standard **GOST R 59092-2020** (MR equipment for medical imaging,
image quality control): signal-to-noise ratio (SNR), image intensity non-uniformity, percent integral
uniformity (PIU). The code was developed to evaluate digital phantoms (KomaMRI, JEMRIS, public datasets)
as a substitute for physical phantoms.

> Status: research code from a student project (NRU MPEI, Moscow). Not a certified quality-control tool.

## What is implemented (`mrphantom_qc`)

| Function | Meaning | GOST R 59092-2020 |
|---|---|---|
| `object_mask`, `roi_fraction` | Otsu object mask; ROI = eroded object covering at least 85 % of it | 7.1.1.4, 7.2.1.4 |
| `nonuniformity_u` | mean absolute deviation of ROI signal / mean signal, % | 7.2.1.4, eq. 10–11 |
| `snr_difference` | SNR from two repeated scans: S / (σ_diff / √2) in the ROI | 7.1.1.4, eq. 2–4 |
| `snr_background` | single-image SNR: S / (σ_background / k), k = 0.655 (one channel) | 7.1.3.4, eq. 8 (see note) |
| `chi_std_factor(n)` | k for n-channel root-sum-of-squares noise (0.655 for n = 1, 0.695 for n = 4) | Appendix D |
| `piu` | percent integral uniformity from 1st/99th percentiles (not defined by the GOST) | – |
| `analyze` | all of the above for one image (or a pair) | – |

Note: GOST 7.1.3 takes σ inside a ROI of the image; this library estimates σ from the background, which is a
common approximation and is the one studied below. Multichannel correction factors from Appendix D are only
partly implemented (`chi_std_factor`).

## Install and test

```bash
pip install -e ".[test,examples]"
pytest
```

```python
import numpy as np, mrphantom_qc as Q
res = Q.analyze(img1, img2)   # img1, img2: 2D magnitude images of the same slice
print(res)                    # PIU, U, SNR_bg, SNR_diff, ROI share
```

## Main finding

Estimating SNR from the image background is biased low at high SNR, because Gibbs ringing from k-space
truncation leaks into the "background". SNR from the difference of two scans is not affected, and a smoothing
window removes the bias. Mean error of the estimate relative to the true SNR (100 noise realisations each):

| true SNR | uniform disc (synthetic), background | uniform disc, difference | uniform square (KomaMRI), background | KomaMRI, difference | KomaMRI + Hamming window, background |
|---|---|---|---|---|---|
| 10 | −0.3 % | +1.1 % | +0.1 % | +0.5 % | +0.5 % |
| 20 | −1.2 % | +0.2 % | −0.4 % | −0.2 % | 0.0 % |
| 50 | −9.8 % | +0.2 % | −3.1 % | −0.1 % | −0.1 % |
| 100 | −30.7 % | +0.1 % | −11.8 % | −0.1 % | +0.1 % |

Files: `results/synthetic_snr_bias.csv`, `results/koma_snr_bias.csv`.

The size of the bias depends on the matrix: the table above uses a 64x64 disc (stronger ringing). In the 128x128
digital-phantom suite (`examples/digital_phantom_suite.py`, `results/suite_errors.csv`) the same estimator gives
-20.4 % at SNR 100 (uniform disc), and the far-background estimate of v0.3 reduces it to about -2 %
(`results/v03_evaluation.csv`).

## Limitations

- On the textured KomaMRI brain phantom the background estimate fails completely (−71 % to −97 %): the object
  fills the field of view and tissue falls into the "background" mask. This is a segmentation failure, not
  only a Gibbs effect; the difference method still works (error below 2.4 %). Anatomical phantoms are therefore
  not suitable for background-based SNR.
- The PTB ACR resolution-phantom slice (Zenodo 10.5281/zenodo.2633785) contains the resolution insert and strong
  coil shading, so PIU / U are not meaningful there; one acquisition only, so no difference-based SNR.
  `examples/analyze_ptb.py` gives SNR (background, k = 0.695) ≈ 34.9 for it; v0.3 detects 4 channels, gives 36.1
  and flags the slice with a defect score of 557.
- Simulations use a single-channel, noise-free EPI 64×64 acquisition at 1.5 T; noise is added afterwards.

## Reproduce

```bash
python examples/synthetic_snr_bias.py                 # synthetic phantoms, no data needed
julia julia/export_noisefree.jl                       # KomaMRI -> Z0_*.csv (needs Julia + KomaMRI)
python examples/analyze_koma_export.py <folder with Z0_*.csv>
python examples/analyze_ptb.py ptb_resolutionphantom_fully_ismrmrd.h5   # data from Zenodo, CC BY 4.0
python examples/digital_phantom_suite.py              # 8 digital phantoms with known U, PIU and SNR (article, section 3-4)
python examples/evaluate_v03.py                       # before/after check of v0.3 on the suite
python examples/analyze_mmr_phantom.py <t2_tse_axi...nii>          # real water phantom, Siemens mMR (SIRF data, CC BY)
python examples/analyze_nifti_robust.py <file.nii> 1 out.csv       # analyze_robust on every slice of a NIfTI volume
```

`julia/Export_noisefree_pluto.jl` is the same export as a Pluto notebook (environment embedded; tested with
Julia 1.12 and KomaMRI 0.9).

## References

- GOST R 59092-2020, *Magnetic resonance equipment for medical imaging. Image quality control. Test methods.*
- KomaMRI.jl: https://github.com/JuliaHealth/KomaMRI.jl
- J. Mayer, PTB ACR resolution phantom data, https://doi.org/10.5281/zenodo.2633785 (CC BY 4.0)

## License

MIT, see `LICENSE`.

## v0.3: robust analysis (`analyze_robust`)

- **Far background** (distance >= 15 % of the image from the object) instead of the ring next to it. It removes most of the Gibbs-ringing bias of single-scan background SNR: error at SNR 100 drops from about -20 % to about -2 %.
- **Channel count** `N` is estimated from the background (mean/std of chi distribution), and the matching factor `k` is used.
- **`U_smooth3`**: U after 3x3 averaging, which removes most of the noise inflation of single-scan U.
- **`defect_score`**: local deviation from the median-filtered image inside the eroded ROI. About 8-10 on defect-free phantoms and about 85-90 with air bubbles in our suite.
- **Warnings**: noisy or non-chi background, masked (zero-filled) background (SNR is then `nan`), defects or inserts in the ROI, low ROI share, low SNR.

```python
from mrphantom_qc import analyze_robust
r = analyze_robust(img1, img2=None)   # img2 = second scan, enables SNR by difference
print(r["SNR"], r["U_smooth3"], r["defect_score"], r["warnings"])
```
Evaluation tables: `results/v03_evaluation.csv`, `results/mmr_robust_slices.csv`, `results/philips_object_robust.csv`.

## Julia (main implementation with KomaMRI)

`julia/gost_core.jl` is the Julia version of the same algorithm (standard library only) and is verified against the
Python code: on real mMR, Philips and synthetic images the object mask, ROI, PIU, U, defect score, channel count and SNR
agree to 12 digits. `julia/GOST_metrics_pluto.jl` (analysis of phantom files) and `julia/Phantom_Simulator_pluto.jl`
(KomaMRI simulation with noise) include it; keep `gost_core.jl` in the same folder as the notebooks.

```bash
julia julia/test_gost_core.jl     # 21 tests (checked with Julia 1.13)
```

```julia
include("julia/gost_core.jl"); using .GostCore
r = GostCore.analyze_robust(img)              # RobustResult: snr, piu, u, u_smooth3, defect_score, n_channels, warnings
r2 = GostCore.analyze_robust(img1, img2)      # SNR from the difference of two scans
```
`gost_metrics` (used by the notebooks) now follows the GOST (ROI >= 85 % of the object, far-background SNR); the former
25 % central ROI version is kept as `gost_metrics_legacy`. The notebooks themselves were not run in the cloud (no KomaMRI there):
run them once on your PC after replacing the three files.

## Repository layout and data
See `docs/STRUCTURE.md`, `data/DATA.md` and `docs/GITHUB_PUSH.md`.
