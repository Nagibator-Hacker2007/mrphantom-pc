"""GOST-style metrics on a real water phantom (Siemens mMR, open SIRF data, Zenodo 10.5281/zenodo.4940072).

Usage:  python examples/analyze_mmr_phantom.py path/to/nifti/t2_tse_axi_20180822174706_4.nii
Needs: nibabel, scipy.  Prints per-slice U, PIU, SNR(background) and the effect of noise averaging on slice 16.
Note: the data set has no repeated scans, so SNR by difference cannot be computed.
"""
import sys, pathlib
import numpy as np, pandas as pd, nibabel as nib
from scipy import ndimage as ndi
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import mrphantom_qc as Q

vol = nib.load(sys.argv[1]).get_fdata()
rows = []
for k in range(vol.shape[2]):
    img = vol[:, :, k]; m = Q.object_mask(img)
    if m.sum() < 1000: continue
    roi = Q.roi_fraction(m); bg = Q.background_mask(m)
    rows.append(dict(slice=k + 1, roi_share=roi.sum() / m.sum(), U=Q.nonuniformity_u(img, roi), PIU=Q.piu(img, roi),
                     SNR_bg_k0655=Q.snr_background(img, roi, bg, k=Q.chi_std_factor(1)),
                     SNR_bg_k0695=Q.snr_background(img, roi, bg, k=Q.chi_std_factor(4))))
df = pd.DataFrame(rows); print(df[["U", "PIU", "SNR_bg_k0655", "SNR_bg_k0695"]].agg(["mean", "std"]).round(2))

k = 15; raw = vol[:, :, k]; avg5 = vol[:, :, k - 2:k + 3].mean(axis=2)
m = Q.object_mask(raw); roi = Q.roi_fraction(m)
sm = ndi.uniform_filter(avg5, 5)
defect = ndi.binary_dilation(roi & (sm < 0.8 * np.median(sm[roi])), iterations=2)   # dark inclusions
good = roi & ~defect
variants = {"raw slice": raw, "3x3": ndi.uniform_filter(raw, 3), "5x5": ndi.uniform_filter(raw, 5),
            "5 slices": avg5, "5 sl. + 3x3": ndi.uniform_filter(avg5, 3), "5 sl. + 5x5": ndi.uniform_filter(avg5, 5)}
out = pd.DataFrame([dict(variant=n, U_with_inclusions=Q.nonuniformity_u(i, roi), U_without=Q.nonuniformity_u(i, good))
                    for n, i in variants.items()])
print(out.round(2).to_string(index=False))
