"""Before/after check of the v0.3 improvements on digital phantoms with known ground truth.

Old: SNR from the near background (3 px ring), raw U.   New: analyze_robust (far background, estimated
channel factor, U after 3x3 smoothing, defect score).   Run: python examples/evaluate_v03.py
Writes results/v03_evaluation.csv
"""
import sys, pathlib, importlib.util
import numpy as np, pandas as pd
root = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(root))
import mrphantom_qc as Q
spec = importlib.util.spec_from_file_location("suite", root / "examples" / "digital_phantom_suite.py")
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)

NAMES = ["uniform (shade 0 %)", "shading 10 %", "shading 20 %", "2 air bubbles, shade 10 %", "4-channel coil, shade 20 %"]

def main(reps=40, seed=7):
    rng = np.random.default_rng(seed); rows = []
    for nm in NAMES:
        kw, nc = S.PHANTOMS[nm]; ideal, A, C = S.noiseless(nm)
        u_true, _ = S.analysis_truth(ideal)
        roi0 = Q.roi_fraction(Q.object_mask(A)); ref = A[roi0].mean(); Zc = S.truncated_complex(S.build(**kw))
        for snr in (10, 20, 50, 100):
            old, new, dif, uraw, usm, ds, nest = [], [], [], [], [], [], []
            for _ in range(reps):
                i1 = S.scan(Zc, C, ref / snr, rng); i2 = S.scan(Zc, C, ref / snr, rng)
                m = Q.object_mask(i1); roi = Q.roi_fraction(m)
                old.append(Q.snr_background(i1, roi, Q.background_mask(m), Q.chi_std_factor(1)) / snr - 1)   # v0.2 default
                a = Q.analyze_robust(i1); new.append(a["SNR_bg"] / snr - 1); nest.append(a["n_channels"] == nc)
                dif.append(Q.analyze_robust(i1, i2)["SNR_diff"] / snr - 1)
                uraw.append(a["U"]); usm.append(a["U_smooth3"]); ds.append(a["defect_score"])
            rows.append(dict(phantom=nm, SNR=snr, U_true=u_true,
                             err_bg_v02_pct=100 * np.mean(old), err_bg_v03_pct=100 * np.mean(new), err_diff_pct=100 * np.mean(dif),
                             U_raw=np.mean(uraw), U_smooth3=np.mean(usm), defect_score=np.mean(ds), channels_correct=np.mean(nest)))
    return pd.DataFrame(rows)

if __name__ == "__main__":
    df = main(); df.to_csv(root / "results" / "v03_evaluation.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 20); print(df.round(2).to_string(index=False))
