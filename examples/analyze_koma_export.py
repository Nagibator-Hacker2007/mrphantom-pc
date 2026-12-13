"""SNR-estimator bias on noise-free KomaMRI images exported by julia/export_noisefree*.jl.

Usage: python examples/analyze_koma_export.py DIR   (DIR holds Z0_<tag>_re.csv / _im.csv)
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import mrphantom_qc as Q

def load(d, tag):
    d = pathlib.Path(d)
    return np.loadtxt(d / f"Z0_{tag}_re.csv", delimiter=",") + 1j * np.loadtxt(d / f"Z0_{tag}_im.csv", delimiter=",")

def apodise(z):
    k = np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(z)))
    w = np.outer(np.hamming(z.shape[0]), np.hamming(z.shape[1]))
    return np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(k * w)))

if __name__ == "__main__":
    d = sys.argv[1]; rng = np.random.default_rng(42); rows = []
    for tag in ("uniform", "brain"):
        for ap in (False, True):
            z = apodise(load(d, tag)) if ap else load(d, tag); A = np.abs(z)
            m = Q.object_mask(A); roi = Q.roi_fraction(m); S = A[roi].mean(); nf = Q.analyze(A)
            for snr in (10, 20, 50, 100):
                sg = S / snr; eb, ed = [], []
                for _ in range(100):
                    n = lambda: np.abs(z + sg * (rng.standard_normal(z.shape) + 1j * rng.standard_normal(z.shape)))
                    r = Q.analyze(n(), n()); eb.append(r["SNR_bg"]); ed.append(r["SNR_diff"])
                rows.append(dict(phantom=tag, hamming=ap, SNR_true=snr,
                                 bg_err_pct=100 * (np.mean(eb) / snr - 1), diff_err_pct=100 * (np.mean(ed) / snr - 1),
                                 PIU_nf=nf["PIU"], U_nf=nf["U"]))
    print(pd.DataFrame(rows).round(2).to_string())
