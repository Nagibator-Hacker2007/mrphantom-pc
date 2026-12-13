"""Digital phantom suite with known ground truth for validating the GOST R 59092-2020 metrics.

Every phantom is a disc (radius 0.40 of the field of view) with a *known* multiplicative
shading (receive/B1 non-uniformity), optional air-bubble defects and optional 4-channel
receive coils.  The ideal image (no k-space truncation, no noise) gives the true U and PIU;
the simulated acquisition truncates k-space to N x N (Gibbs ringing) and adds complex Gaussian
noise of known sigma (two independent scans), so the SNR is known too.  The estimators of
mrphantom_qc are then compared with the truth.

Run:  python examples/digital_phantom_suite.py
Writes results/suite_noisefree.csv, results/suite_errors.csv, results/suite_roi_share.csv
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import mrphantom_qc as Q

N, SS, R = 128, 4, 0.40
SNRS = (10, 20, 50, 100)


def _grid():
    n = N * SS
    y, x = (np.mgrid[:n, :n] + 0.5) / n - 0.5
    return x, y


def build(shade=0.0, tilt=0.0, bubbles=()):
    """Oversampled object: disc with shading g = 1 - shade*(r/R)^2 + tilt*x/R, bubbles are zeros."""
    x, y = _grid()
    r2 = x**2 + y**2
    obj = np.where(r2 < R**2, 100.0 * (1 - shade * r2 / R**2 + tilt * x / R), 0.0)
    for bx, by, br in bubbles:
        obj[(x - bx)**2 + (y - by)**2 < br**2] = 0.0
    return obj


def ideal_image(obj):
    """Box-average to N x N: what an ideal (non-truncated) scan of the object would show."""
    return obj.reshape(N, SS, N, SS).mean(axis=(1, 3))


def truncated_complex(obj):
    """k-space truncated to N x N (Gibbs ringing), as in a real acquisition."""
    n = N * SS
    k = np.fft.fftshift(np.fft.fft2(obj)); c = n // 2
    kc = k[c - N // 2:c + N // 2, c - N // 2:c + N // 2] / SS**2
    return np.fft.ifft2(np.fft.ifftshift(kc))


def coil_maps(n_coils, width=0.45):
    """Smooth Gaussian receive sensitivities of coils placed on a ring around the object."""
    y, x = (np.mgrid[:N, :N] + 0.5) / N - 0.5
    maps = []
    for k in range(n_coils):
        a = 2 * np.pi * (k + 0.5) / n_coils
        maps.append(np.exp(-((x - 0.45 * np.cos(a))**2 + (y - 0.45 * np.sin(a))**2) / (2 * width**2)))
    return np.array(maps)


PHANTOMS = {  # name: (kwargs of build, number of coils)
    "uniform (shade 0 %)":     (dict(shade=0.0), 1),
    "shading 10 %":            (dict(shade=0.10), 1),
    "shading 20 %":            (dict(shade=0.20), 1),
    "shading 30 %":            (dict(shade=0.30), 1),
    "shading 40 %":            (dict(shade=0.40), 1),
    "tilt 20 %":               (dict(tilt=0.20), 1),
    "2 air bubbles, shade 10 %": (dict(shade=0.10, bubbles=((0.15, 0.10, 0.025), (-0.20, -0.12, 0.025))), 1),
    "4-channel coil, shade 20 %": (dict(shade=0.20), 4),
}


def noiseless(name):
    kw, nc = PHANTOMS[name]
    obj = build(**kw)
    ideal = ideal_image(obj)
    Z = truncated_complex(obj)
    if nc == 1:
        return ideal, np.abs(Z), None
    C = coil_maps(nc)
    rss = lambda a: np.sqrt((np.abs(C * a) ** 2).sum(0))
    return rss(ideal), rss(Z), C


def scan(Z, C, sigma, rng):
    n = lambda shape: sigma * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))
    if C is None:
        return np.abs(Z + n(Z.shape))
    return np.sqrt((np.abs(C * Z + n(C.shape)) ** 2).sum(0))


def analysis_truth(ideal):
    m = Q.object_mask(ideal); roi = Q.roi_fraction(m)
    return Q.nonuniformity_u(ideal, roi), Q.piu(ideal, roi)


def main(reps=100, seed=42):
    rng = np.random.default_rng(seed)
    rows_nf, rows_err = [], []
    for name, (kw, nc) in PHANTOMS.items():
        ideal, A, C = noiseless(name)
        u_true, piu_true = analysis_truth(ideal)
        nf = Q.analyze(A)
        rows_nf.append(dict(phantom=name, U_true=u_true, U_truncated=nf["U"],
                            PIU_true=piu_true, PIU_truncated=nf["PIU"], ROI_share=nf["roi_share"]))
        roi_ref = Q.roi_fraction(Q.object_mask(A)); S = A[roi_ref].mean()
        k_right = Q.chi_std_factor(nc)
        Zc = truncated_complex(build(**kw))
        for snr in SNRS:
            sg = S / snr; acc = {"U1": [], "Uavg": [], "PIU": [], "bg": [], "bg_k1": [], "diff": []}
            for _ in range(reps):
                i1, i2 = scan(Zc, C, sg, rng), scan(Zc, C, sg, rng)
                a = Q.analyze(i1, i2, k=k_right)
                acc["U1"].append(a["U"]); acc["PIU"].append(a["PIU"])
                acc["bg"].append(a["SNR_bg"]); acc["diff"].append(a["SNR_diff"])
                acc["bg_k1"].append(Q.analyze(i1, k=Q.chi_std_factor(1))["SNR_bg"])
                avg = 0.5 * (i1 + i2)
                acc["Uavg"].append(Q.nonuniformity_u(avg, Q.roi_fraction(Q.object_mask(avg))))
            rel = lambda v: 100 * (np.mean(v) / snr - 1)
            rows_err.append(dict(phantom=name, coils=nc, SNR=snr, U_true=u_true,
                                 U_single=np.mean(acc["U1"]), U_avg2=np.mean(acc["Uavg"]),
                                 PIU_true=piu_true, PIU_meas=np.mean(acc["PIU"]),
                                 err_SNR_bg_pct=rel(acc["bg"]), err_SNR_bg_k0655_pct=rel(acc["bg_k1"]),
                                 err_SNR_diff_pct=rel(acc["diff"])))
    # ROI share sensitivity on the shading-20 % phantom (noise-free, truncated)
    ideal, A, _ = noiseless("shading 20 %"); m = Q.object_mask(A); rows_roi = []
    ut = Q.nonuniformity_u
    for f in (0.25, 0.50, 0.70, 0.85, 0.95):
        roi = Q.roi_fraction(m, f); roi_i = roi
        rows_roi.append(dict(roi_share_set=f, roi_share_actual=roi.sum() / m.sum(),
                             U_measured=ut(A, roi), U_ideal_same_roi=ut(ideal, roi_i),
                             PIU_measured=Q.piu(A, roi)))
    return pd.DataFrame(rows_nf), pd.DataFrame(rows_err), pd.DataFrame(rows_roi)


if __name__ == "__main__":
    out = pathlib.Path(__file__).resolve().parents[1] / "results"
    nf, err, roi = main()
    nf.to_csv(out / "suite_noisefree.csv", index=False)
    err.to_csv(out / "suite_errors.csv", index=False)
    roi.to_csv(out / "suite_roi_share.csv", index=False)
    pd.set_option("display.width", 200, "display.max_columns", 20)
    print(nf.round(2).to_string(index=False)); print(err.round(2).to_string(index=False)); print(roi.round(3).to_string(index=False))
