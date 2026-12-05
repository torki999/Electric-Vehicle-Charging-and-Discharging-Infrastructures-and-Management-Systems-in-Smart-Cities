"""Round-2 analyses for energies-4562205.

Reproduces the primary DerSimonian-Laird estimates of the four outcomes and adds
(i) variance-free analyses for Outcomes B-D (median with a distribution-free
order-statistic interval, sign test, unweighted mean), and
(ii) service-oriented planning values for fleets derived from the predictive
distribution of each outcome, plus the redundancy implied by Outcome A.
Standard library only (Python 3.8+). Usage: python r2_analyses.py <folder with meta_*.csv>
"""
import csv, math, sys, os
from statistics import median

D = sys.argv[1] if len(sys.argv) > 1 else "."

# ---------- distribution helpers (no SciPy) ----------
def betacf(a, b, x):
    MAXIT, EPS, FPMIN = 300, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > FPMIN else FPMIN); h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > FPMIN else FPMIN)
        c = 1.0 + aa / c; c = c if abs(c) > FPMIN else FPMIN
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > FPMIN else FPMIN)
        c = 1.0 + aa / c; c = c if abs(c) > FPMIN else FPMIN
        de = d * c; h *= de
        if abs(de - 1.0) < EPS: break
    return h

def betainc(a, b, x):
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(lbeta + a * math.log(x) + b * math.log(1 - x))
    if x < (a + 1) / (a + b + 2):
        return front * betacf(a, b, x) / a
    return 1.0 - front * betacf(b, a, 1 - x) / b

def t_cdf(t, df):
    x = df / (df + t * t)
    p = 0.5 * betainc(df / 2.0, 0.5, x)
    return 1 - p if t > 0 else p

def t_ppf(q, df):
    lo, hi = -1e3, 1e3
    for _ in range(200):
        mid = (lo + hi) / 2
        if t_cdf(mid, df) < q: lo = mid
        else: hi = mid
    return (lo + hi) / 2

def binom_cdf(k, n, p=0.5):
    return sum(math.comb(n, i) * p**i * (1 - p)**(n - i) for i in range(0, k + 1))

Z = 1.959963984540054

# ---------- DerSimonian-Laird ----------
def dl(y, v):
    w = [1 / vi for vi in v]
    sw = sum(w); yfe = sum(wi * yi for wi, yi in zip(w, y)) / sw
    Q = sum(wi * (yi - yfe) ** 2 for wi, yi in zip(w, y))
    k = len(y)
    C = sw - sum(wi * wi for wi in w) / sw
    tau2 = max(0.0, (Q - (k - 1)) / C) if k > 1 else 0.0
    ws = [1 / (vi + tau2) for vi in v]
    th = sum(wi * yi for wi, yi in zip(ws, y)) / sum(ws)
    se = math.sqrt(1 / sum(ws))
    return dict(theta=th, se=se, tau2=tau2, Q=Q, k=k, yfe=yfe, sefe=math.sqrt(1 / sw),
                I2=max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0, w=ws)

def pred_q(res, q):
    df = res["k"] - 2
    return res["theta"] + t_ppf(q, df) * math.sqrt(res["tau2"] + res["se"] ** 2)

# ---------- Outcome A ----------
A = list(csv.DictReader(open(os.path.join(D, "meta_charge_success.csv"))))
def ft(r, n): return math.asin(math.sqrt(r / (n + 1))) + math.asin(math.sqrt((r + 1) / (n + 1)))
def ift(y, nbar):
    s = math.sin(y)
    inner = 1 - (s + (s - 1 / s) / nbar) ** 2
    return 0.5 * (1 - math.copysign(1, math.cos(y)) * math.sqrt(max(0.0, inner)))
yA = [ft(int(r["events"]), int(r["n"])) for r in A]
vA = [1 / (int(r["n"]) + 0.5) for r in A]
nbar = len(A) / sum(1 / int(r["n"]) for r in A)
rA = dl(yA, vA)
def bt(x): return 100 * ift(x, nbar)
print("Outcome A: pooled %.1f (%.1f, %.1f), PI %.1f to %.1f, tau %.3f, I2 %.1f%%" % (
    bt(rA["theta"]), bt(rA["theta"] - Z * rA["se"]), bt(rA["theta"] + Z * rA["se"]),
    bt(pred_q(rA, 0.025)), bt(pred_q(rA, 0.975)), math.sqrt(rA["tau2"]), 100 * rA["I2"]))
sub = {}
for mod in ("Measured", "Survey"):
    idx = [i for i, r in enumerate(A) if r["modality"] == mod]
    nb = len(idx) / sum(1 / int(A[i]["n"]) for i in idx)
    rr = dl([yA[i] for i in idx], [vA[i] for i in idx])
    sub[mod] = 100 * ift(rr["theta"], nb)
    print("   subgroup %-8s %.1f" % (mod, sub[mod]))
pA10 = bt(pred_q(rA, 0.10))
print("   predictive 10th percentile (planning value at 90%% assurance): %.1f" % pA10)

# ---------- Outcomes B-D ----------
def load(fn, eff, lo, hi):
    rows = list(csv.DictReader(open(os.path.join(D, fn))))
    y = [float(r[eff]) for r in rows]
    sd = []
    ranged = [(float(r[hi]) - float(r[lo])) / math.sqrt(12) if r[lo] and r[hi] else None for r in rows]
    cvs = [s / abs(yi) for s, yi in zip(ranged, y) if s is not None]
    cv = median(cvs)
    for s, yi in zip(ranged, y):
        sd.append(s if s is not None else cv * abs(yi))
    return rows, y, [s * s for s in sd], cv

out = {}
for lab, fn, eff, lo, hi in (("B", "meta_peak_reduction.csv", "effect_pct", "lo_pct", "hi_pct"),
                              ("C", "meta_v2g_degradation.csv", "effect_pp", "lo_pp", "hi_pp"),
                              ("D", "meta_cost_saving.csv", "effect_pct", "lo_pct", "hi_pct")):
    rows, y, v, cv = load(fn, eff, lo, hi)
    r = dl(y, v)
    k = len(y)
    srt = sorted(y)
    # distribution-free interval for the median: widest symmetric order statistics
    # (j-th smallest to j-th largest) whose coverage is >= 0.95, else the full range
    best = None
    for j in range(1, k // 2 + 1):
        cov = 1 - 2 * binom_cdf(j - 1, k)
        if cov >= 0.95: best = (j, cov)
    j, cov = best if best else (1, 1 - 2 * binom_cdf(0, k))
    pos = sum(1 for x in y if x > 0); neg = sum(1 for x in y if x < 0); n = pos + neg
    p_sign = min(1.0, 2 * binom_cdf(min(pos, neg), n))
    mean_u = sum(y) / k
    sd_u = math.sqrt(sum((x - mean_u) ** 2 for x in y) / (k - 1))
    tq = t_ppf(0.975, k - 1)
    out[lab] = dict(r=r, y=y, median=median(y), lo=srt[j - 1], hi=srt[k - j], cov=cov,
                    pos=pos, n=n, p_sign=p_sign, mean_u=mean_u,
                    ci_u=(mean_u - tq * sd_u / math.sqrt(k), mean_u + tq * sd_u / math.sqrt(k)),
                    q10=pred_q(r, 0.10), q90=pred_q(r, 0.90),
                    p_le0=t_cdf((0 - r["theta"]) / math.sqrt(r["tau2"] + r["se"] ** 2), k - 2))
    print("Outcome %s: pooled %.2f (%.2f, %.2f), PI %.2f to %.2f, tau %.2f, I2 %.1f%%, CV %.3f" % (
        lab, r["theta"], r["theta"] - Z * r["se"], r["theta"] + Z * r["se"],
        pred_q(r, 0.025), pred_q(r, 0.975), math.sqrt(r["tau2"]), 100 * r["I2"], cv))
    o = out[lab]
    print("   variance-free: median %.1f, distribution-free %.1f%% interval %.1f to %.1f; "
          "sign test %d/%d positive, two-sided p = %.3f; unweighted mean %.1f (t-CI %.1f, %.1f)" % (
          o["median"], 100 * o["cov"], o["lo"], o["hi"], o["pos"], o["n"], o["p_sign"],
          o["mean_u"], o["ci_u"][0], o["ci_u"][1]))
    print("   predictive 10th pct %.1f, 90th pct %.1f, P(true effect <= 0 at a new site) %.3f" % (
          o["q10"], o["q90"], o["p_le0"]))

# one-estimate-per-study sign test for B (campus arms averaged)
yB = out["B"]["y"]
b_study = [yB[0], yB[1], yB[2], yB[3], (yB[4] + yB[5] + yB[6]) / 3, yB[7]]
pos = sum(1 for x in b_study if x > 0)
print("   B one estimate per study: %d/%d positive, p = %.3f, median %.1f" % (
      pos, len(b_study), 2 * binom_cdf(len(b_study) - pos, len(b_study)), median(b_study)))

# ---------- Fleet translation of Outcome A ----------
print("\nFleet redundancy implied by first-attempt success p (independent attempts):")
N, target = 50, 0.99
for lab, p in (("pooled", bt(rA["theta"]) / 100), ("measured subgroup", sub["Measured"] / 100),
               ("survey subgroup", sub["Survey"] / 100), ("90%-assurance (10th pct)", pA10 / 100),
               ("operator availability", 0.965)):
    q = 1 - p
    m_v = math.ceil(math.log(1 - target) / math.log(q))
    m_f = math.ceil(math.log(1 - target ** (1 / N)) / math.log(q))
    print("  %-26s p=%.3f  failed 1st attempts per %d vehicles=%.1f  P(vehicle charged | 2 attempts)=%.3f  "
          "attempts for 99%% per vehicle=%d  attempts for 99%% all %d vehicles=%d  P(all %d charged | 1 attempt)=%.2e" % (
          lab, p, N, N * q, 1 - q * q, m_v, N, m_f, N, p ** N))
