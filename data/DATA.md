# Data

Everything in this folder is **phantom or synthetic data**. No patient or volunteer scans are stored in this repository
(see `.gitignore`; use `tools/anonymize_dicom.py` and keep real scans out of git).

## Included here

### `phantoms_small/` – small digital phantoms (KomaMRI input files)
| file | size, bytes | sha256 |
|---|---|---|
| brain.h5 | 1 557 832 | 69d7f8a62d738771442cc1ab9f2ba359e26ac7067d42a49d97a3198fd69789c4 |
| brain_susceptibility.h5 | 1 557 832 | 8f4e0adf80bc86244a622a2bc8b4db6632ce03ea899b433f68211646be9d4741 |
| brain_motion.phantom | 429 552 | 6835bced3f2539165a7c2491b0a736f4f1070e0f6fc85b2ec65cec9cd1c4d408 |
| column1d.h5 | 90 632 | fc74027ff8742cb674113a0e765b0633423522566316e0126155522259a9af47 |
| contracting_ring.phantom | 1 044 144 | 8e21759cf299ce0f4c709cdca0906a9461ff0e33b50d377727c129c279049087 |
| shepplogan.h5 | 402 632 | 040c1cb8a81a46b51092a30d4f3135c2cfe5946f16aba51b668c3d01cc264011 |
| sphere_chemical_shift.h5 | 402 632 | bb7705e5d042ee3fd8d09b00c283068dd7595aa98bb2c7c158fc85bc9ab532c3 |
| motion_jemris.dat | 226 162 | 765e5d9279f445b49b25e50040587930164f2793b04ddb3c78d85bdaa3e81fd8 |

**Origin and licence: to be confirmed by the repository owner before publishing.** These are the standard example
phantoms used with KomaMRI; the exact source and licence of each file were not recorded in this project. Check them
against the KomaMRI repository / documentation and add the licence line here, or delete the folder before the first push.
`motion_jemris.dat` is a motion file, not an image, and is not read by the GOST notebook.

### `koma_noisefree_exports/` – own noise-free KomaMRI simulations
`Z0_uniform_*` and `Z0_brain_*` (real/imaginary parts of the noise-free image, CSV), produced by
`julia/export_noisefree.jl`; `export_info.txt` records the settings. Used by `examples/analyze_koma_export.py`
and `examples/synthetic_snr_bias.py`.

## Not included (download yourself)

| data | where | used by |
|---|---|---|
| PTB ACR resolution phantom, ISMRMRD (`ptb_resolutionphantom_*_ismrmrd.h5`) | Zenodo, doi 10.5281/zenodo.2633785 (CC BY 4.0 per the dataset page) | `examples/analyze_ptb.py`, `Phantom_Simulator_pluto.jl` (put in `data/ptb/`) |
| Siemens mMR phantom / Philips OBJECT (NIfTI) | SIRF, Zenodo doi 10.5281/zenodo.4940072 (check the licence on the record) | `examples/analyze_mmr_phantom.py`, `examples/analyze_nifti_robust.py` |
| further Koma phantoms (`<uuid>.h5`, 160–180 MB each, nine files) | not redistributable here: over GitHub's 100 MB file limit and of unrecorded origin | the 28-file test in `GOST_metrics_pluto.jl` loads them as `/dataset/rec_std`, which is a small summary array (8x1), so they come out as "Не определён" |
| head MRI images (`*.jpg`) and Slicer scene images (`*.png`) | clinical pictures of unrecorded origin, not included | only demonstrate that a patient image fails the GOST criteria |

## Results of the 28-file run in `GOST_metrics_pluto.jl` (12 Dec 2026 version of the notebook)
0 passed, 11 "Не пройден", 13 "Не определён", 4 load errors. This is expected: the set holds heads and sample
phantoms, not homogeneous QC phantoms. Known loader gaps: `.h5` files with `/dataset/rec_std`, raw ISMRMRD (PTB),
`.dat` motion files.
