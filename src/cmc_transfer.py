"""Conditional mass-function transfer. Units: Msun, pc, kpc, Myr."""
import math
import numpy as np
from scipy.optimize import brentq

WINDOW = 2000.
METHODS = ("zero", "minus_half", "minus_one", "slope_difference", "exposure")
# Shorthand for 2-body relaxation (mean stellar mass .5), flat 220 km/s circular orbit.
# Both are comparison proxies, never independent extra terms in the matching distance.
def features(mass, rh, rg, z, age):
    if min(mass, rh, rg, z, age) <= 0 or not np.isfinite([mass, rh, rg, z, age]).all():
        raise ValueError("Positive finite structure required")
    rj = (4.30091e-3*mass*(1000*rg)**2/(2*220**2))**(1/3)
    n = mass/.5
    trh = .138*math.sqrt(n)*rh**1.5/(math.sqrt(.0044985*.5)*math.log(.4*n))
    return dict(mass=mass, rh=rh, rg=rg, z=z, age=age,
                filling=rh/rj, age_over_trh=age/trh)


def distance(a, b):
    # Scale hyperparameters, NOT observational errors.
    return math.sqrt(sum((math.log(a[k]/b[k])/s)**2 for k, s in
                         (("mass", .3), ("rh", .3), ("rg", math.log(2)), ("z", .5*math.log(10)))))


def exposure_weights(times, window=WINDOW):
    """Integrate piecewise linear member counts over the trailing window."""
    t = np.asarray(times, float)
    if (t.size < 2 or not np.isfinite(t).all() or window <= 0 or
            t[-1]-t[0] < window or np.any(np.diff(t) <= 0)):
        raise ValueError("Need ordered snapshots bracketing the entire exposure")
    dt = np.diff(t)
    overlap = np.maximum(0., t[1:]-np.maximum(t[:-1], t[-1]-window))
    left = overlap**2/(2*dt)
    return np.r_[left, 0.] + np.r_[0., overlap-left]


def gamma_fit(logm, exposure, escape_counts, log_mean):
    """Conditional Poisson slope given total escapes, fine log-mass cells."""
    if (np.any(exposure < 0) or exposure.sum() <= 0 or
            np.any((exposure == 0) & (escape_counts > 0))):
        raise ValueError("Escapers outside sampled exposure")
    x = logm-logm.mean()
    return brentq(lambda d: np.average(logm, weights=exposure*np.exp(x*d))-log_mean, -30., 30.)


def power_integral(lo, hi, exponent):
    k = exponent + 1
    if abs(k) < 1e-10:
        return np.log(hi/lo)
    return lo**k*np.expm1(k*np.log(hi/lo))/k


def k_cut(alpha, lo, hi, cut):
    """Expected MS count above a diagnostic mass threshold per MS solar mass."""
    if cut >= hi:
        return 0.
    return power_integral(max(lo, cut), hi, alpha)/power_integral(lo, hi, alpha+1)


def broken_k(low, high, lo, hi, cut, br=.4):
    """Continuous broken power law. Slopes are fixed literature inputs."""
    def integral(x, order):
        return sum(br**(-s)*power_integral(a, b, s+order)
                   for a, b, s in [(x, min(hi, br), low), (max(x, br), hi, high)] if b > a)
    return integral(max(cut, lo), 0)/integral(lo, 1)


def mass_curve_k(alpha, lo, hi, curve):
    """Selection probabilities, linearly interpolated in mass. No extrapolation."""
    mass, prob = curve
    if (len(mass) < 2 or len(prob) != len(mass) or not np.isfinite([mass, prob]).all()
            or mass[0] > lo or mass[-1] < hi or np.any(np.diff(mass) <= 0)
            or np.min(prob) < 0 or np.max(prob) > 1):
        raise ValueError("Invalid detection response or insufficient mass support")
    edges = np.r_[lo, mass[(mass > lo) & (mass < hi)], hi]
    p = np.interp(edges, mass, prob)
    a, b = edges[:-1], edges[1:]
    s = np.diff(p)/(b-a)
    cnt = (p[:-1]-a*s)*power_integral(a, b, alpha)+s*power_integral(a, b, alpha+1)
    return float(cnt.sum()/power_integral(lo, hi, alpha+1))


def fit_pair(members, epoch, esc, lo, hi, minimum=50, window=WINDOW):
    """Same unbinned dN/dm fit and inclusive mass limits for both MS populations."""
    from cmc_calibration import slope
    if not (np.isfinite([lo, hi, epoch, window]).all() and 0 < lo < hi and window > 0):
        raise ValueError("Invalid mass interval or escape window")
    use = ((esc[:, 0] > epoch-window) & (esc[:, 0] <= epoch) &
           (esc[:, 1] >= lo) & (esc[:, 1] <= hi))
    lost = esc[use, 1]
    e, ne = slope(lost, lo, hi, minimum)
    g, ng = slope(members, lo, hi, minimum)
    return dict(alpha_gc=g, alpha_esc=e, delta=e-g, n_gc=ng, n_esc=ne), lost, use


def fit_sample(ms, t, esc, lo, hi, minimum=50, window=WINDOW):
    """ms: sorted arrays. esc columns: time, mass, specific energy in CMC units."""
    from cmc_calibration import slope
    weights = exposure_weights(t, window)
    pair, lost, use = fit_pair(ms[-1], t[-1], esc, lo, hi, minimum, window)
    # Integrate the time exposure using cumulative counts on the same mass edges.
    edges = np.geomspace(lo, hi, 257)
    x = np.log(edges)
    h = np.zeros(256)
    for a, w in zip(ms, weights, strict=True):
        if w > 0:
            pos = np.searchsorted(a, edges)
            pos[-1] = np.searchsorted(a, hi, side="right")
            h += w*np.diff(pos)
    def fit(k):
        counts = np.histogram(lost, bins=edges[::k])[0]
        q = x[::k]
        return gamma_fit((q[1:]+q[:-1])/2, h.reshape(-1, k).sum(axis=1),
                         counts, np.log(lost).mean())

    gamma = fit(1)
    # E>0 is a sensitivity split, not a reliable physical tag of escape mechanism.
    negative = lost[esc[use, 2] <= 0]
    diff = slope(negative, lo, hi, minimum)[0]-pair["alpha_esc"] if len(negative) >= minimum else None
    relevant = np.diff(t)[np.asarray(t[1:]) > t[-1]-window]
    return dict(**pair, gamma=gamma,
                gamma_numerical_change=abs(gamma-fit(2)), positive_E_count=pair["n_esc"]-len(negative),
                alpha_esc_change_nonpositive_E=diff, gap_myr=float(max(relevant)),
                time_supported=bool(max(relevant) <= WINDOW/2 and len(relevant) >= 3)), lost


def nearest(target, pool, k=3):
    """One snapshot per independent model; drop the whole held-out archive."""
    seen = set()
    chosen = []
    for r in sorted(pool, key=lambda r: (distance(target, r), r["model"], r["age"])):
        if r["sha"] == target.get("sha") or r["model"] == target.get("model"):
            continue
        if r["sha"] in seen:
            continue
        seen.add(r["sha"])
        chosen.append(r)
        if len(chosen) == k:
            break
    return chosen


def predictions(donors):
    if not donors:
        raise ValueError("No independent donors")
    return dict(zip(METHODS, [0., -.5, -1., float(np.mean([d["delta"] for d in donors])),
                              float(np.mean([d["gamma"] for d in donors]))]))


def validate(rows, context, lo, hi, cuts, curve=None):
    """One row per held-out model. Never use its escape labels to choose donors."""
    if len({r["sha"] for r in rows}) != len(rows):
        raise ValueError("One epoch per archive required for validation")
    results = []
    for held in rows:
        donors = nearest(held, rows)
        if len(donors) != 3:
            continue
        for method, offset in predictions(donors).items():
            alpha = held["alpha_gc"]+offset
            r = dict(**context, model=held["model"], method=method, predicted_delta=offset,
                     age_match=held.get("age_ok"), time_supported=held.get("time_supported"),
                     train_age_match=all(d.get("age_ok", False) for d in donors),
                     max_train_distance=max(distance(held, d) for d in donors),
                     train_ids=",".join(str(d["model"]) for d in donors),
                     error_alpha=alpha-held["alpha_esc"], heldout_escapers=held["n_esc"])
            for key, cut in cuts.items():
                pred = (mass_curve_k(alpha, lo, hi, curve) if key == "response"
                        else k_cut(alpha, lo, hi, cut))
                if key == "g20":
                    pred -= k_cut(alpha, lo, hi, max(cut, held["ms_end"]))
                true = held[key+"_truth"]
                r[key+"_truth"] = true
                r[key+"_pred"] = pred
                r[key+"_error_dex"] = math.log10(pred/true) if pred > 0 and true > 0 else None
            results.append(r)
    return results
