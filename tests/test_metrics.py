
import numpy as np
from mrphantom_qc import *
def disc(n=64, r=0.38):
    y, x = np.mgrid[:n, :n]/n-0.5; return (x**2+y**2 < r**2).astype(float)
def noisy(clean, sigma, rng):
    return np.abs(clean+sigma*(rng.standard_normal(clean.shape)+1j*rng.standard_normal(clean.shape)))
def test_chi_factor():
    assert abs(chi_std_factor(1)-0.655) < 1e-3 and abs(chi_std_factor(4)-0.695) < 1e-3
def test_uniform_noise_free():
    r = analyze(disc()*100.0); assert r["PIU"] > 99.9 and r["U"] < 1e-9 and r["roi_share"] >= 0.85
def test_snr_known():
    rng = np.random.default_rng(1); c = disc(128)*100.0
    a = [analyze(noisy(c, 5, rng), noisy(c, 5, rng)) for _ in range(30)]
    assert abs(np.mean([x["SNR_bg"] for x in a])-20) < 1.0
    assert abs(np.mean([x["SNR_diff"] for x in a])-20) < 1.0
def test_u_known():
    d = disc() > 0; img = np.where(d, 100.0, 0.0)
    img[d] += np.where((np.indices(img.shape).sum(0) % 2)[d] == 1, 10.0, -10.0)
    assert abs(nonuniformity_u(img, d)-10) < 0.5
def test_roi_share():
    m = object_mask(disc(128)); s = roi_fraction(m).sum()/m.sum(); assert 0.85 <= s < 0.95

def test_estimate_n_channels():
    rng = np.random.default_rng(3); c = disc(128)*100.0
    bg = background_mask_far(object_mask(c))
    n1 = np.abs(rng.standard_normal(c.shape)+1j*rng.standard_normal(c.shape))*5
    img1 = np.where(c > 0, c, n1)
    n4 = np.sqrt(sum(np.abs(rng.standard_normal(c.shape)+1j*rng.standard_normal(c.shape))**2 for _ in range(4)))*5
    img4 = np.where(c > 0, c, n4)
    assert estimate_n_channels(img1, bg)[0] == 1
    assert estimate_n_channels(img4, bg)[0] == 4

def test_far_background_reduces_gibbs_bias():
    rng = np.random.default_rng(5); c = disc(128)*100.0
    img = noisy(c, 1.0, rng)                         # SNR 100
    r = analyze_robust(img)
    assert abs(r["SNR_bg"]/100-1) < 0.10

def test_smoothing_reduces_noise_inflation():
    rng = np.random.default_rng(6); c = disc(128)*100.0
    r = analyze_robust(noisy(c, 5, rng))
    assert r["U_smooth3"] < 0.5*r["U"]

def test_defect_score_flags_bubble():
    c = disc(128)*100.0; clean = analyze_robust(c)
    b = c.copy(); y, x = np.mgrid[:128, :128]; b[(x-64)**2+(y-64)**2 < 25] = 0
    assert analyze_robust(b)["defect_score"] > 3*max(clean["defect_score"], 10)

def test_zero_background_gives_undefined_snr():
    c = disc(128)*100.0                              # noise-free, zero background
    r = analyze_robust(c)
    assert np.isnan(r["SNR_bg"]) and any("zeros" in w for w in r["warnings"])

def test_defect_warning_text():
    c = disc(128)*100.0; y, x = np.mgrid[:128, :128]; c[(x-64)**2+(y-64)**2 < 25] = 0
    assert any("defect_score" in w for w in analyze_robust(c)["warnings"])
