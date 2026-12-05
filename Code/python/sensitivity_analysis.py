"""Sensitivity analyses for the four random-effects meta-analyses
(energies-4562205, revision R1).

Reads the four meta-analytic datasets supplied with the manuscript
(meta_charge_success.csv, meta_peak_reduction.csv, meta_v2g_degradation.csv,
meta_cost_saving.csv) and reproduces the primary DerSimonian-Laird results,
then re-estimates each outcome under alternative estimators, variance
assumptions, dependence handling, leave-one-out deletion and alternative
data extractions.

Usage:  python sensitivity_analysis.py <folder containing the CSVs>
Output: a printed report and sensitivity_results.csv in the working directory.
Requires numpy, scipy and pandas.
"""
import sys
import numpy as np
import pandas as pd
from scipy import optimize, stats

Z = stats.norm.ppf(0.975)


# --------------------------------------------------------------------------
# Core estimators
# --------------------------------------------------------------------------
def tau2_dl(y, v):
    w = 1 / v
    fe = np.sum(w * y) / np.sum(w)
    q = np.sum(w * (y - fe) ** 2)
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    return max(0.0, (q - (len(y) - 1)) / c), q, fe


def tau2_reml(y, v):
    def nll(t2):
        w = 1 / (v + t2)
        mu = np.sum(w * y) / np.sum(w)
        return 0.5 * (np.sum(np.log(v + t2)) + np.log(np.sum(w))
                      + np.sum(w * (y - mu) ** 2))
    return max(0.0, optimize.minimize_scalar(
        nll, bounds=(0, 1e6), method="bounded",
        options={"xatol": 1e-10}).x)


def tau2_pm(y, v):
    k = len(y)

    def f(t2):
        w = 1 / (v + t2)
        mu = np.sum(w * y) / np.sum(w)
        return np.sum(w * (y - mu) ** 2) - (k - 1)
    return 0.0 if f(0) <= 0 else optimize.brentq(f, 0, 1e7)


def pool(y, v, est="DL", hksj=False):
    """Random-effects pooling. est in {'DL','REML','PM','FE'}."""
    y, v = np.asarray(y, float), np.asarray(v, float)
    k = len(y)
    t2_dl, q, fe = tau2_dl(y, v)
    t2 = {"DL": t2_dl, "REML": tau2_reml(y, v) if k > 1 else 0.0,
          "PM": tau2_pm(y, v) if k > 1 else 0.0, "FE": 0.0}[est]
    w = 1 / (v + t2)
    mu = np.sum(w * y) / np.sum(w)
    se = np.sqrt(1 / np.sum(w))
    if hksj and k > 1:
        se = se * np.sqrt(np.sum(w * (y - mu) ** 2) / (k - 1))
        crit = stats.t.ppf(0.975, k - 1)
        p = 2 * stats.t.sf(abs(mu / se), k - 1)
    else:
        crit = Z
        p = 2 * stats.norm.sf(abs(mu / se))
    tp = stats.t.ppf(0.975, k - 2) if k > 2 else np.nan
    return dict(k=k, mu=mu, lo=mu - crit * se, hi=mu + crit * se, p=p,
                tau=np.sqrt(t2), tau2=t2, Q=q, I2=max(0.0, (q - (k - 1)) / q) * 100 if q > 0 else 0.0,
                pi_lo=mu - tp * np.sqrt(t2 + se ** 2) if not (hksj or est == "FE") else np.nan,
                pi_hi=mu + tp * np.sqrt(t2 + se ** 2) if not (hksj or est == "FE") else np.nan,
                fe=fe)


# --------------------------------------------------------------------------
# Outcome A: proportions on the Freeman-Tukey double-arcsine scale
# --------------------------------------------------------------------------
def ft(r, n):
    return np.arcsin(np.sqrt(r / (n + 1))) + np.arcsin(np.sqrt((r + 1) / (n + 1))), 1 / (n + 0.5)


def ift(t, n):
    """Miller (1978) back-transform with the harmonic-mean sample size.

    Values outside the attainable range of the transform map to 0% or 100%."""
    nh = len(n) / np.sum(1 / np.asarray(n, float))
    t_min = np.arcsin(np.sqrt(1 / (nh + 1)))
    t_max = np.arcsin(np.sqrt(nh / (nh + 1))) + np.pi / 2
    if t <= t_min:
        return 0.0
    if t >= t_max:
        return 100.0
    s = np.sin(t)
    val = np.clip(1 - (s + (s - 1 / s) / nh) ** 2, 0, 1)
    return 100 * 0.5 * (1 - np.sign(np.cos(t)) * np.sqrt(val))


def pool_A(r, n, est="DL", hksj=False):
    y, v = ft(np.asarray(r, float), np.asarray(n, float))
    res = pool(y, v, est, hksj)
    out = dict(res)
    for key in ("mu", "lo", "hi", "pi_lo", "pi_hi", "fe"):
        out[key] = ift(res[key], n) if np.isfinite(res[key]) else np.nan
    return out


def pool_A_logit(r, n, est="DL"):
    r, n = np.asarray(r, float), np.asarray(n, float)
    y, v = np.log(r / (n - r)), 1 / r + 1 / (n - r)
    res = pool(y, v, est)
    ex = lambda x: 100 / (1 + np.exp(-x))
    return dict(res, mu=ex(res["mu"]), lo=ex(res["lo"]), hi=ex(res["hi"]),
                pi_lo=ex(res["pi_lo"]), pi_hi=ex(res["pi_hi"]), fe=ex(res["fe"]))


def glmm_A(r, n):
    """Random-intercept binomial GLMM by maximum likelihood (dense-grid integration)."""
    r, n = np.asarray(r, float), np.asarray(n, float)
    z = np.linspace(-9, 9, 40001)
    dz = z[1] - z[0]
    lphi = stats.norm.logpdf(z)

    def nll(par):
        mu, lt = par
        ll = 0.0
        for ri, ni in zip(r, n):
            eta = mu + np.exp(lt) * z
            lp = ri * eta - ni * np.logaddexp(0, eta) + lphi
            m = lp.max()
            ll += m + np.log(np.sum(np.exp(lp - m)) * dz)
        return -ll
    fit = optimize.minimize(nll, [1.3, np.log(0.4)], method="Nelder-Mead",
                            options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 40000})
    mu, best = fit.x[0], fit.fun

    def prof(m):
        return optimize.minimize_scalar(lambda l: nll([m, l]), bounds=(-6, 2), method="bounded").fun
    lo = optimize.brentq(lambda m: prof(m) - best - 1.920729, mu - 3, mu)
    hi = optimize.brentq(lambda m: prof(m) - best - 1.920729, mu, mu + 3)
    ex = lambda x: 100 / (1 + np.exp(-x))
    return dict(k=len(r), mu=ex(mu), lo=ex(lo), hi=ex(hi), tau=np.exp(fit.x[1]))


# --------------------------------------------------------------------------
# Continuous outcomes: within-study SD rules used in the manuscript
# --------------------------------------------------------------------------
def sds(df, effect, lo, hi, divisor=np.sqrt(12), cv_mult=1.0, rule="proportional"):
    y = df[effect].to_numpy(float)
    has = df[lo].notna().to_numpy()
    sd = np.full(len(y), np.nan)
    sd[has] = (df[hi].to_numpy(float)[has] - df[lo].to_numpy(float)[has]) / divisor
    if (~has).any():
        if rule == "proportional":
            cv = np.median(sd[has] / np.abs(y[has]))
            sd[~has] = cv_mult * cv * np.abs(y[~has])
        elif rule == "constant":
            sd[~has] = np.median(sd[has])
    return y, sd


def equal_weights(y):
    y = np.asarray(y, float)
    k = len(y)
    m, h = y.mean(), stats.t.ppf(0.975, k - 1) * y.std(ddof=1) / np.sqrt(k)
    return dict(k=k, mu=m, lo=m - h, hi=m + h, p=2 * stats.t.sf(abs(m / (y.std(ddof=1) / np.sqrt(k))), k - 1))


def loo(fun, items):
    rows = []
    for i in range(len(items)):
        rows.append((i, fun(np.arange(len(items)) != i)))
    return rows


# --------------------------------------------------------------------------
def main(folder):
    A = pd.read_csv(f"{folder}/meta_charge_success.csv")
    B = pd.read_csv(f"{folder}/meta_peak_reduction.csv")
    C = pd.read_csv(f"{folder}/meta_v2g_degradation.csv")
    D = pd.read_csv(f"{folder}/meta_cost_saving.csv")
    rA, nA = A.events.to_numpy(float), A.n.to_numpy(float)
    yB, sB = sds(B, "effect_pct", "lo_pct", "hi_pct")
    yC, sC = sds(C, "effect_pp", "lo_pp", "hi_pp")
    yD, sD = sds(D, "effect_pct", "lo_pct", "hi_pct")
    out = []

    def add(analysis, outcome, r, note=""):
        out.append(dict(analysis=analysis, outcome=outcome, k=r.get("k"),
                        estimate=r["mu"], ci_lo=r["lo"], ci_hi=r["hi"], p=r.get("p", np.nan),
                        pi_lo=r.get("pi_lo", np.nan), pi_hi=r.get("pi_hi", np.nan),
                        tau=r.get("tau", np.nan), note=note))

    # Primary and estimator variants
    for est, hk, lab in [("DL", False, "Primary: DerSimonian-Laird"), ("FE", False, "Fixed effect"),
                         ("REML", False, "REML"), ("PM", False, "Paule-Mandel"),
                         ("REML", True, "REML + Knapp-Hartung")]:
        add(lab, "A", pool_A(rA, nA, est, hk))
        add(lab, "B", pool(yB, sB ** 2, est, hk))
        add(lab, "C", pool(yC, sC ** 2, est, hk))
        add(lab, "D", pool(yD, sD ** 2, est, hk))
    add("Logit transform (DL)", "A", pool_A_logit(rA, nA))
    add("Binomial GLMM (ML)", "A", glmm_A(rA, nA))

    # Variance assumptions (continuous outcomes)
    for lab, kw in [("Range/4 instead of range/sqrt(12)", dict(divisor=4.0)),
                    ("Imputed CV doubled", dict(cv_mult=2.0)),
                    ("Constant SD for unranged studies", dict(rule="constant"))]:
        for name, df, eff, lo, hi in [("B", B, "effect_pct", "lo_pct", "hi_pct"),
                                      ("C", C, "effect_pp", "lo_pp", "hi_pp"),
                                      ("D", D, "effect_pct", "lo_pct", "hi_pct")]:
            if name == "C" and lab != "Range/4 instead of range/sqrt(12)":
                continue  # every C study reports a range: no imputation to vary
            y, s = sds(df, eff, lo, hi, **kw)
            add(lab, name, pool(y, s ** 2))
    add("Equal weights (t-based CI)", "B", equal_weights(yB))
    add("Equal weights (t-based CI)", "C", equal_weights(yC))
    add("Equal weights (t-based CI)", "D", equal_weights(yD))

    # Dependence: three arms of one campus study in Outcome B
    campus = B.study.str.startswith("Wohlfarth").to_numpy()
    cvB = np.median(((B.hi_pct - B.lo_pct) / np.sqrt(12) / B.effect_pct.abs()).dropna())
    yb1 = np.r_[yB[~campus], yB[campus].mean()]
    sb1 = np.r_[sB[~campus], cvB * yB[campus].mean()]
    add("One estimate per study (campus arms averaged)", "B", pool(yb1, sb1 ** 2))

    # Leave-one-out (DL)
    for name, fun, labels in [
        ("A", lambda m: pool_A(rA[m], nA[m]), A.study + " " + A.year.astype(str)),
        ("B", lambda m: pool(yB[m], sB[m] ** 2), B.id + " " + B.study),
        ("C", lambda m: pool(yC[m], sC[m] ** 2), C.id + " " + C.study),
        ("D", lambda m: pool(yD[m], sD[m] ** 2), D.id + " " + D.study)]:
        for i, r in loo(fun, labels):
            add(f"Leave-one-out: without {labels.iloc[i]}", name, r)

    # Alternative data extractions (to be confirmed against the full texts)
    rA2 = rA.copy(); rA2[A.year.to_numpy() == 2023] = np.round(0.80 * nA[A.year.to_numpy() == 2023])
    add("J.D. Power 2023 at 20% failed visits", "A", pool_A(rA2, nA))
    keep = A.year.to_numpy() != 2021
    add("J.D. Power 2021 excluded", "A", pool_A(rA[keep], nA[keep]))
    add("Both A checks", "A", pool_A(rA2[keep], nA[keep]))
    yC2, sC2 = yC.copy(), sC.copy()
    sag = C.study.str.startswith("Sagaria").to_numpy()
    sC2[sag] = sC[sag] * 3.1 / yC[sag]; yC2[sag] = 3.1
    add("Sagaria at 3.1 pp (0.31%/yr x 10 yr)", "C", pool(yC2, sC2 ** 2))
    ud = C.study.str.startswith("Uddin").to_numpy()
    add("Uddin excluded (horizon not stated)", "C", pool(yC[~ud], sC[~ud] ** 2))
    add("Both C checks", "C", pool(yC2[~ud], sC2[~ud] ** 2))

    res = pd.DataFrame(out)
    res.to_csv("sensitivity_results.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 200, "display.max_rows", 200, "display.max_colwidth", 60)
    show = res.copy()
    for c in ("estimate", "ci_lo", "ci_hi", "pi_lo", "pi_hi", "tau"):
        show[c] = show[c].map(lambda x: "" if pd.isna(x) else f"{x:.2f}")
    show["p"] = show["p"].map(lambda x: "" if pd.isna(x) else f"{x:.3f}")
    print(show.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "CSVs")
