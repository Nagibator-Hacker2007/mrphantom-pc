# Publishing to GitHub (do this yourself, from your own account)

Nothing here is pushed automatically. Before the first push check, in this order:

1. **No personal data.** `git status` must not list `*.dcm`, `KEY_*.csv`, `anon_out/`. Real scans of volunteers go
   into the repository only with their explicit written consent and only after `tools/anonymize_dicom.py`.
2. **Licence of `data/phantoms_small/`.** Confirm the origin (see `data/DATA.md`) or delete the folder.
3. **README claims.** Numbers in README.md and README.ru.md must match the article (they do as of 13 Dec 2026).
4. **Julia notebooks.** Run `julia julia/test_gost_core.jl` (21 tests) and open both Pluto notebooks once.

Commands (PowerShell, from the folder that contains `mrphantom-qc`):

```
cd mrphantom-qc
git init
git add .
git status            # read the list
git commit -m "mrphantom-qc 0.3.0: GOST R 59092-2020 phantom QC metrics (Python and Julia)"
git branch -M main
git remote add origin https://github.com/<your-login>/mrphantom-qc.git
git push -u origin main
```

Create the empty repository `mrphantom-qc` on github.com first (no README, no licence: they already exist here).
Suggested repository description: "SNR, uniformity and PIU of MRI phantom images after GOST R 59092-2020; Python and Julia (KomaMRI)".
Suggested topics: mri, phantom, quality-control, snr, komamri, julia, python.
