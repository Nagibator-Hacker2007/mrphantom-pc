
"""Image-quality metrics for MRI phantom images (GOST R 59092-2020 style). Version 0.3.

Magnitude images only. Pure numpy/scipy.
RAYLEIGH_K: std of Rayleigh background / sigma (single channel) = 0.655.
"""
import numpy as np
from scipy import ndimage as ndi

RAYLEIGH_K = 0.655

def chi_std_factor(n_coils):
    """std/sigma of the root-sum-of-squares background (chi, 2N dof); N=1 -> 0.655, N=4 -> 0.695."""
    from scipy.special import gammaln
    n = n_coils
    mean = np.sqrt(2)*np.exp(gammaln(n+0.5)-gammaln(n))
    return float(np.sqrt(2*n-mean**2))

def otsu(img, bins=256):
    h, e = np.histogram(img.ravel(), bins=bins)
    c = (e[:-1]+e[1:])/2
    w0 = np.cumsum(h); w1 = w0[-1]-w0
    m0 = np.cumsum(h*c)/np.maximum(w0, 1)
    m1 = (np.sum(h*c)-np.cumsum(h*c))/np.maximum(w1, 1)
    return c[np.argmax(w0*w1*(m0-m1)**2)]

def object_mask(img):
    m = img > otsu(img)
    m = ndi.binary_opening(m, iterations=1)
    lab, n = ndi.label(m)
    if n > 1:
        sizes = ndi.sum(m, lab, range(1, n+1)); m = lab == (1+np.argmax(sizes))
    return ndi.binary_fill_holes(m)

def roi_fraction(mask, fraction=0.85):
    """Smallest erosion keeping ROI area >= fraction of the object (GOST: ROI >= 85 %)."""
    a0 = mask.sum(); roi = mask
    for _ in range(200):
        nxt = ndi.binary_erosion(roi)
        if nxt.sum() < fraction*a0: break
        roi = nxt
    return roi

def background_mask(mask, margin=3, edge=2):
    bg = ~ndi.binary_dilation(mask, iterations=margin)
    bg[:edge] = bg[-edge:] = False; bg[:, :edge] = bg[:, -edge:] = False
    return bg

def piu(img, roi):
    s = img[roi]; lo, hi = np.percentile(s, [1, 99])
    return 100*(1-(hi-lo)/(hi+lo))

def nonuniformity_u(img, roi):
    """Mean absolute deviation from the ROI mean, % of the mean (verify against GOST item 7.2)."""
    s = img[roi]; return 100*np.mean(np.abs(s-s.mean()))/s.mean()

def snr_background(img, roi, bg, k=RAYLEIGH_K):
    sd = img[bg].std(ddof=1)
    return np.inf if sd == 0 else img[roi].mean()/(sd/k)

def snr_difference(img1, img2, roi):
    """SNR from two repeated scans: mean / (std(difference)/sqrt2) in the ROI."""
    d = (img1-img2)[roi]
    return 0.5*(img1[roi].mean()+img2[roi].mean())/(d.std(ddof=1)/np.sqrt(2))

def analyze(img1, img2=None, roi_share=0.85, k=RAYLEIGH_K):
    m = object_mask(img1); roi = roi_fraction(m, roi_share); bg = background_mask(m)
    out = dict(object_px=int(m.sum()), roi_px=int(roi.sum()), roi_share=float(roi.sum()/m.sum()),
               PIU=float(piu(img1, roi)), U=float(nonuniformity_u(img1, roi)),
               SNR_bg=float(snr_background(img1, roi, bg, k)))
    if img2 is not None: out['SNR_diff'] = float(snr_difference(img1, img2, roi))
    return out


# ---------------------------------------------------------------- v0.3 additions
def chi_mean_over_std(n_coils):
    """mean/std of the root-sum-of-squares background (chi, 2N dof): 1.91 for N=1, 3.9 for N=4."""
    from scipy.special import gammaln
    n = n_coils
    mean = np.sqrt(2)*np.exp(gammaln(n+0.5)-gammaln(n))
    return float(mean/np.sqrt(2*n-mean**2))

def estimate_n_channels(img, bg, n_max=32):
    """Effective number of channels N from the background statistics (mean/std of a chi(2N) variable).

    Returns (N, ok). ok is False when the background is not close to a noise-only chi distribution
    (ratio outside the possible range or N hits a bound), e.g. after filtering or with residual signal.
    """
    v = img[bg]; r = v.mean()/v.std(ddof=1)
    grid = np.arange(1, n_max+1); ratios = np.array([chi_mean_over_std(n) for n in grid])
    n = int(grid[np.argmin(np.abs(ratios-r))])
    ok = bool(ratios[0]*0.93 <= r <= ratios[-1]*1.05 and n < n_max)
    return n, ok

def background_mask_far(mask, dist_frac=0.10, edge=2):
    """Background pixels at least dist_frac*min(image size) away from the object.

    Gibbs ringing decays with distance, so a far background is less contaminated than a ring close to the object."""
    d = ndi.distance_transform_edt(~mask)
    bg = d >= dist_frac*min(mask.shape)
    bg[:edge] = bg[-edge:] = False; bg[:, :edge] = bg[:, -edge:] = False
    return bg

def u_smoothed(img, roi, size=3):
    """Non-uniformity after a size x size mean filter (NEMA practice): suppresses the noise contribution to U."""
    return nonuniformity_u(ndi.uniform_filter(img, size), roi)

def defect_score(img, roi, size=5, bg_size=25):
    """Largest local deviation, %: smoothed image vs. its own large-scale median, inside the ROI.

    Smooth shading changes little over bg_size pixels, small defects (bubbles, voids) change a lot."""
    sm = ndi.uniform_filter(img, size)
    ref = ndi.median_filter(sm, size=bg_size)
    dev = 100*np.abs(sm-ref)/np.maximum(ref, 1e-12)
    inner = ndi.binary_erosion(roi, iterations=bg_size//2)   # keep the median window inside the object
    return float(dev[inner if inner.any() else roi].max())

def analyze_robust(img1, img2=None, roi_share=0.85, dist_frac=0.15):
    """Analysis with automatic method choice and warnings.

    SNR: from the difference of two scans when img2 is given, else from the far background with the
    channel factor estimated from the background itself. U is reported raw and after 3x3 smoothing."""
    m = object_mask(img1); roi = roi_fraction(m, roi_share)
    bg_near = background_mask(m); bg_far = background_mask_far(m, dist_frac)
    if bg_far.sum() < 500: bg_far = background_mask_far(m, 0.10)      # fallback for tight fields of view
    bg = bg_far if bg_far.sum() >= 500 else bg_near
    n_ch, ok = estimate_n_channels(img1, bg)
    k = chi_std_factor(n_ch if ok else 1)
    warn = []
    snr_bg = float(snr_background(img1, roi, bg, k))
    out = dict(object_px=int(m.sum()), roi_px=int(roi.sum()), roi_share=float(roi.sum()/m.sum()),
               PIU=float(piu(img1, roi)), U=float(nonuniformity_u(img1, roi)), U_smooth3=float(u_smoothed(img1, roi)),
               defect_score=defect_score(img1, roi), n_channels=n_ch, SNR_bg=snr_bg, bg_px=int(bg.sum()))
    if img2 is not None:
        out['SNR_diff'] = float(snr_difference(img1, img2, roi)); out['SNR'] = out['SNR_diff']; out['SNR_method'] = 'difference'
    else:
        out['SNR'] = snr_bg; out['SNR_method'] = 'background'
        if snr_bg > 20: warn.append('background SNR is biased low at high SNR (Gibbs ringing); use two scans')
    zero_share = float((img1[bg] == 0).mean()) if bg.sum() else 1.0
    out['bg_zero_share'] = zero_share
    if zero_share > 0.05:      # masked / zero-filled data: the background holds no noise
        out['SNR_bg'] = float('nan')
        if img2 is None: out['SNR'] = float('nan'); out['SNR_method'] = 'undefined'
        warn.append('background contains %.0f %% exact zeros (masked or filtered data): SNR is undefined, use two scans' % (100*zero_share))
    if bg_far.sum() < 500: warn.append('far background has <500 pixels; near background used')
    if not ok: warn.append('background is not a clean chi distribution; SNR by background is unreliable')
    if out['roi_share'] < roi_share-0.02: warn.append('ROI share below %.0f %%' % (100*roi_share))
    if m.sum() > 0.6*m.size: warn.append('object fills most of the image; mask/background may be wrong')
    if out['defect_score'] > 30: warn.append('defect_score>30: local structures inside the ROI (bubbles, inserts, inclusions); U and PIU describe them, not the uniformity of the liquid')
    if out['SNR'] < 50: warn.append('SNR<50: single-scan U is inflated by noise; use U_smooth3 or averaged scans')
    out['warnings'] = warn
    return out
