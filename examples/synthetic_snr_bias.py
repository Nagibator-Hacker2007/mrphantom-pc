"""Synthetic test of SNR estimators: background (single image) vs. difference of two scans.

A disc phantom is rendered at 8x oversampling, its k-space is truncated to 64x64
(this creates Gibbs ringing), complex Gaussian noise of known sigma is added, and
the two GOST-style SNR estimates are compared with the true SNR.
Run:  python examples/synthetic_snr_bias.py   (writes results/synthetic_snr_bias.csv)
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import mrphantom_qc as Q

N, SS = 64, 8
PHANTOMS = {"uniform": [(0.38, 100.0)],
            "brain-like": [(0.38, 100.0), (0.30, 60.0), (0.18, 85.0), (0.07, 30.0)]}

def acquire(layers, apod=False):
    n = N * SS
    y, x = (np.mgrid[:n, :n] + 0.5) / n - 0.5
    r2 = x**2 + y**2
    img = np.zeros((n, n))
    for r, val in layers:
        img[r2 < r**2] = val
    k = np.fft.fftshift(np.fft.fft2(img)); c = n // 2
    kc = k[c - N // 2:c + N // 2, c - N // 2:c + N // 2] / SS**2
    if apod:
        w = np.hamming(N); kc = kc * np.outer(w, w)
    return np.fft.ifft2(np.fft.ifftshift(kc))

def main(reps=100, seed=42):
    rng = np.random.default_rng(seed); rows = []
    for name, layers in PHANTOMS.items():
        for apod in (False, True):
            Z = acquire(layers, apod); A = np.abs(Z)
            m = Q.object_mask(A); roi = Q.roi_fraction(m); S = A[roi].mean()
            nf = Q.analyze(A)
            for snr in (10, 20, 50, 100):
                sg = S / snr; eb, ed = [], []
                for _ in range(reps):
                    noisy = lambda: np.abs(Z + sg * (rng.standard_normal(Z.shape) + 1j * rng.standard_normal(Z.shape)))
                    r = Q.analyze(noisy(), noisy()); eb.append(r["SNR_bg"]); ed.append(r["SNR_diff"])
                rows.append(dict(phantom=name, apod=apod, SNR_true=snr,
                                 bg_err_pct=100 * (np.mean(eb) / snr - 1),
                                 diff_err_pct=100 * (np.mean(ed) / snr - 1),
                                 PIU_noisefree=nf["PIU"], U_noisefree=nf["U"]))
    df = pd.DataFrame(rows).round(2)
    out = pathlib.Path(__file__).resolve().parents[1] / "results" / "synthetic_snr_bias_rerun.csv"
    df.to_csv(out, index=False); print(df.to_string()); print("written", out)

if __name__ == "__main__":
    main()
