"""Reconstruct the PTB ACR resolution phantom (fully sampled, 4 coils) and compute metrics.

Data (CC BY 4.0, not included): https://doi.org/10.5281/zenodo.2633785
Usage: python examples/analyze_ptb.py ptb_resolutionphantom_fully_ismrmrd.h5
Note: this slice contains the ACR resolution insert, so PIU/U are not meaningful for GOST uniformity.
"""
import sys, pathlib
import numpy as np, h5py
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import mrphantom_qc as Q

with h5py.File(sys.argv[1]) as h:
    d = h["dataset/data"][()]
nS = int(d[0]["head"]["number_of_samples"]); nC = int(d[0]["head"]["active_channels"])
K = np.zeros((256, nS, nC), complex)
for x in d:
    K[x["head"]["idx"]["kspace_encode_step_1"]] = x["data"].view(np.complex64).reshape(nC, nS).T
I = np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(K, axes=(0, 1)), axes=(0, 1)), axes=(0, 1))
A = np.sqrt((np.abs(I) ** 2).sum(-1)); c = nS // 2; A = A[:, c - 128:c + 128]   # drop 2x readout oversampling
k = Q.chi_std_factor(nC)
m = Q.object_mask(A); roi = Q.roi_fraction(m); bg = Q.background_mask(m)
print(f"ROI share {roi.sum()/m.sum():.2f}  SNR_bg(k={k:.3f}) {Q.snr_background(A, roi, bg, k):.1f}  "
      f"PIU {Q.piu(A, roi):.1f}  U {Q.nonuniformity_u(A, roi):.1f}")
r = Q.analyze_robust(A)      # v0.3: far background, channel count from the background, defect score, warnings
print(f"v0.3: channels {r['n_channels']}  SNR_bg {r['SNR_bg']:.1f}  U_smooth3 {r['U_smooth3']:.1f}  defect_score {r['defect_score']:.0f}")
for w in r["warnings"]: print("  warning:", w)
