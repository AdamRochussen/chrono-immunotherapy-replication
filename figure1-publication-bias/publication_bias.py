"""
Time of day may not matter for immunotherapy administration
Adam M Rochussen, Salk Institute for Biological Studies

Publication-bias analysis behind Figure 1b: small-study-effect tests and
trim-and-fill adjustment of the time-of-day immune checkpoint inhibitor
meta-analysis of Inoue et al., JAMA Netw Open 2026.

For each outcome (overall survival, progression-free survival) this script:

  1. converts each study's hazard ratio and 95% CI to a log HR and standard
     error, SE = [ln(upper) - ln(lower)] / (2 x 1.96);
  2. pools them with a DerSimonian-Laird random-effects model;
  3. tests for small-study effects with Egger's regression and Begg's rank
     correlation test;
  4. imputes symmetry-restoring studies by Duval & Tweedie trim-and-fill
     (L0 estimator) and re-pools.

The funnel plots themselves were drawn in GraphPad Prism from these numbers;
the imputed points are written out so they can be replotted.

Usage:  python3 publication_bias.py          (run from this folder)

Requires numpy and scipy.  Outputs go to results/.
"""

import csv
import os

import numpy as np
from scipy import stats

DATA = os.path.join("data", "extracted_hazard_ratios.csv")
OUTDIR = "results"
Z = stats.norm.ppf(0.975)          # 1.959964


# ---------------------------------------------------------------- data ------
def load(path):
    """Study-level log HRs and standard errors, restricted to the studies
    included in the Inoue et al. meta-analysis."""
    rows = [r for r in csv.DictReader(open(path)) if r["in_inoue"] == "1"]
    for r in rows:
        r["y"] = np.log(float(r["hr"]))
        r["se"] = (np.log(float(r["ucl"])) - np.log(float(r["lcl"]))) / (2 * Z)
    return rows


# ------------------------------------------------------- meta-analysis ------
def dersimonian_laird(y, v):
    """Random-effects pooled estimate (DerSimonian-Laird)."""
    k = len(y)
    w = 1 / v
    mu_fixed = np.sum(w * y) / np.sum(w)
    Q = np.sum(w * (y - mu_fixed) ** 2)
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - (k - 1)) / c)
    ws = 1 / (v + tau2)
    return dict(mu=np.sum(ws * y) / np.sum(ws), se=np.sqrt(1 / np.sum(ws)), k=k)


def egger(y, se):
    """Egger's regression test: regress y/se on 1/se and test the intercept."""
    z, precision = y / se, 1 / se
    X = np.column_stack([np.ones_like(precision), precision])
    b, *_ = np.linalg.lstsq(X, z, rcond=None)
    resid = z - X @ b
    df = len(y) - 2
    cov = (resid @ resid / df) * np.linalg.inv(X.T @ X)
    t = b[0] / np.sqrt(cov[0, 0])
    return dict(intercept=b[0], p=2 * stats.t.sf(abs(t), df))


def begg(y, v):
    """Begg's rank correlation test between standardised effect and variance."""
    w = 1 / v
    mu_fixed = np.sum(w * y) / np.sum(w)
    se_fixed = np.sqrt(1 / np.sum(w))
    standardised = (y - mu_fixed) / np.sqrt(v - se_fixed ** 2)
    tau, p = stats.kendalltau(standardised, v)
    return dict(tau=tau, p=p)


def trim_and_fill(y, v, max_iter=50):
    """Duval & Tweedie trim-and-fill with the L0 estimator.

    Missing studies are assumed to lie on the right (the null / no-benefit
    side), so the series is flipped and the right tail trimmed iteratively
    until the estimated number of missing studies is stable.
    """
    ys = -y                                   # flip: missing side becomes left
    k = len(ys)
    k0 = 0
    for _ in range(max_iter):
        order = np.argsort(ys)
        keep = order[: k - k0] if k0 > 0 else order
        mu = dersimonian_laird(ys[keep], v[keep])["mu"]
        d = ys - mu
        ranks = stats.rankdata(np.abs(d))
        Tn = np.sum(ranks[d > 0])
        L0 = (4 * Tn - k * (k + 1)) / (2 * k - 1)
        k0_new = max(0, int(round(L0)))
        if k0_new == k0:
            break
        k0 = k0_new

    order = np.argsort(ys)
    keep = order[: k - k0] if k0 > 0 else order
    mu = dersimonian_laird(ys[keep], v[keep])["mu"]
    trimmed = order[k - k0:] if k0 > 0 else np.array([], dtype=int)
    y_fill = 2 * mu - ys[trimmed]             # mirror the trimmed studies
    v_fill = v[trimmed]
    pooled = dersimonian_laird(np.r_[ys, y_fill], np.r_[v, v_fill])
    return dict(k0=k0, y_fill=-y_fill, v_fill=v_fill,
                mu=-pooled["mu"], se=pooled["se"])


# ------------------------------------------------------------- report -------
def hr_ci(mu, se):
    return "{:.2f} ({:.2f}-{:.2f})".format(
        np.exp(mu), np.exp(mu - Z * se), np.exp(mu + Z * se))


def main():
    rows = load(DATA)
    os.makedirs(OUTDIR, exist_ok=True)

    summary, imputed = [], []
    for outcome, label in (("OS", "Overall survival"),
                           ("PFS", "Progression-free survival")):
        sub = [r for r in rows if r["outcome"] == outcome]
        y = np.array([r["y"] for r in sub])
        se = np.array([r["se"] for r in sub])
        v = se ** 2

        re = dersimonian_laird(y, v)
        eg = egger(y, se)
        bg = begg(y, v)
        tf = trim_and_fill(y, v)

        summary.append(dict(
            outcome=outcome,
            description=label,
            k=re["k"],
            pooled_hr=hr_ci(re["mu"], re["se"]),
            egger_intercept=round(eg["intercept"], 3),
            egger_p=round(eg["p"], 4),
            begg_tau=round(bg["tau"], 3),
            begg_p=round(bg["p"], 4),
            studies_imputed=tf["k0"],
            adjusted_hr=hr_ci(tf["mu"], tf["se"]),
        ))

        for yf, vf in zip(tf["y_fill"], np.sqrt(tf["v_fill"])):
            imputed.append(dict(outcome=outcome, hr=round(float(np.exp(yf)), 4),
                                log_hr=round(float(yf), 6),
                                se_log_hr=round(float(vf), 6)))

        print("\n{} ({} studies)".format(label, re["k"]))
        print("  Random-effects HR      {}".format(hr_ci(re["mu"], re["se"])))
        print("  Egger's test           intercept {:+.2f}, p = {:.4f}".format(
            eg["intercept"], eg["p"]))
        print("  Begg's test            tau {:+.2f}, p = {:.4f}".format(
            bg["tau"], bg["p"]))
        print("  Trim-and-fill          {} studies imputed (k0 = {})".format(
            tf["k0"], tf["k0"]))
        print("  Adjusted HR            {}".format(hr_ci(tf["mu"], tf["se"])))

    with open(os.path.join(OUTDIR, "publication_bias_summary.csv"), "w",
              newline="") as f:
        w = csv.DictWriter(f, list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    with open(os.path.join(OUTDIR, "trim_and_fill_imputed_points.csv"), "w",
              newline="") as f:
        w = csv.DictWriter(f, ["outcome", "hr", "log_hr", "se_log_hr"])
        w.writeheader()
        w.writerows(imputed)

    print("\nWritten to {}/".format(OUTDIR))


if __name__ == "__main__":
    main()
