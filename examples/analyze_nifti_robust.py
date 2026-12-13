"""Run analyze_robust on every n-th slice of a NIfTI phantom volume and save a CSV.

Data (CC BY, not included): SIRF phantom NIfTI files, https://doi.org/10.5281/zenodo.4940072
Usage:  python examples/analyze_nifti_robust.py <file.nii> [step] [out.csv]
Example: python examples/analyze_nifti_robust.py t2_tse_axi_20180822174706_4.nii 1 results/mmr_robust_slices.csv
The slice axis is the last one. Requires nibabel and pandas (pip install nibabel pandas).
"""
import sys, pathlib
import numpy as np, pandas as pd, nibabel as nib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import mrphantom_qc as Q

path = sys.argv[1]
step = int(sys.argv[2]) if len(sys.argv) > 2 else 1
out = sys.argv[3] if len(sys.argv) > 3 else None
vol = np.squeeze(np.asarray(nib.load(path).dataobj)).astype(float)
rows = []
for k in range(0, vol.shape[2], step):
    r = Q.analyze_robust(vol[:, :, k])
    row = {key: val for key, val in r.items() if key != "warnings"}
    row.update(slice=k, n_warn=len(r["warnings"]), warnings=" | ".join(r["warnings"]))
    rows.append(row)
df = pd.DataFrame(rows)
pd.set_option("display.width", 220)
print(df[["slice", "object_px", "roi_share", "PIU", "U", "U_smooth3", "defect_score", "n_channels", "SNR", "SNR_method"]].round(2).to_string(index=False))
if out:
    df.to_csv(out, index=False)
