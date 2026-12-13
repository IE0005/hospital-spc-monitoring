"""
Hospital Length-of-Stay Statistical Process Monitoring (SPC)
- Phase I / Phase II X-bar & S charts of daily LOS
- p-chart of prolonged-stay rate
- EWMA and CUSUM charts
- Analysis of Means (ANOM) across 5 facilities
- Shift-detection study: average days to detect a LOS increase (Shewhart vs EWMA vs CUSUM)
Run: python analysis.py
"""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln
from common_data import load

ROOT = Path(__file__).parent; FIG, OUT = ROOT / "figures", ROOT / "outputs"
FIG.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True)
plt.rcParams.update({"figure.dpi": 120, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": .3, "font.size": 9})
BLUE, RED, GREY, ORANGE = "#1f5fa8", "#c0392b", "#7f8c8d", "#e67e22"
R = {}
d = load()
d = d[d.vdate < "2013-01-01"]                          # full calendar year 2012
FAC = "E"                                             # highest-volume, highest-LOS facility
e = d[d.facid == FAC]
PRO = 7                                               # "prolonged stay" = LOS > 7 days
R["admissions_2012"], R["facility"] = len(d), FAC
R["facility_admissions"], R["facility_mean_los"] = len(e), e.lengthofstay.mean()

# ---------------------------------------------------------------- X-bar & S (daily subgroups, variable n)
g = e.groupby("vdate").lengthofstay.agg(["mean", "std", "size"]).reset_index()
ph1 = g.vdate < "2012-07-01"                           # Phase I: Jan-Jun sets the limits
xbb = np.average(g[ph1]["mean"], weights=g[ph1]["size"])
sbar = np.sqrt(np.average(g[ph1]["std"] ** 2, weights=g[ph1]["size"] - 1))
c4 = lambda n: np.sqrt(2 / (n - 1)) * np.exp(gammaln(n / 2) - gammaln((n - 1) / 2))
n = g["size"]; A3 = 3 / (c4(n) * np.sqrt(n))
g["ucl"], g["lcl"] = xbb + A3 * sbar, xbb - A3 * sbar
B = 3 * np.sqrt(1 - c4(n) ** 2) / c4(n)
g["s_ucl"], g["s_lcl"] = sbar * (1 + B), (sbar * (1 - B)).clip(lower=0)
g["ooc"] = (g["mean"] > g.ucl) | (g["mean"] < g.lcl)
g["s_ooc"] = (g["std"] > g.s_ucl) | (g["std"] < g.s_lcl)
R["xbar_center"], R["sbar"] = xbb, sbar
R["xbar_ooc_phase1"], R["xbar_ooc_phase2"] = int(g[ph1].ooc.sum()), int(g[~ph1].ooc.sum())
R["s_ooc_total"] = int(g.s_ooc.sum())
R["expected_false_alarms_per_year"] = 365 * 0.0027

fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 5.2), sharex=True)
a1.plot(g.vdate, g["mean"], lw=.8, color=BLUE)
a1.plot(g.vdate, g.ucl, color=RED, ls="--", lw=.8); a1.plot(g.vdate, g.lcl, color=RED, ls="--", lw=.8)
a1.axhline(xbb, color=GREY, lw=1); a1.axvline(pd.Timestamp("2012-07-01"), color="k", ls=":", lw=1)
a1.scatter(g.vdate[g.ooc], g["mean"][g.ooc], color=RED, s=25, zorder=5, label="Out of control")
a1.text(pd.Timestamp("2012-03-15"), a1.get_ylim()[1] * .985, "Phase I (set limits)", fontsize=8)
a1.text(pd.Timestamp("2012-09-15"), a1.get_ylim()[1] * .985, "Phase II (monitor)", fontsize=8)
a1.set(ylabel="Mean LOS (days)", title=f"X-bar chart: daily mean length of stay, Facility {FAC}"); a1.legend(fontsize=7, loc="lower left")
a2.plot(g.vdate, g["std"], lw=.8, color=BLUE); a2.plot(g.vdate, g.s_ucl, color=RED, ls="--", lw=.8)
a2.plot(g.vdate, g.s_lcl, color=RED, ls="--", lw=.8); a2.axhline(sbar, color=GREY, lw=1)
a2.scatter(g.vdate[g.s_ooc], g["std"][g.s_ooc], color=RED, s=25, zorder=5)
a2.set(ylabel="SD of LOS", title="S chart")
fig.tight_layout(); fig.savefig(FIG / "01_xbar_s_chart.png"); plt.close()

# ---------------------------------------------------------------- p-chart: prolonged-stay rate
p = e.assign(pro=e.lengthofstay > PRO).groupby("vdate").pro.agg(["sum", "size"]).reset_index()
pbar = p["sum"].sum() / p["size"].sum()
p["p"] = p["sum"] / p["size"]; sig = np.sqrt(pbar * (1 - pbar) / p["size"])
p["ucl"], p["lcl"] = pbar + 3 * sig, (pbar - 3 * sig).clip(lower=0)
p["ooc"] = (p.p > p.ucl) | (p.p < p.lcl)
R["pchart_pbar"], R["pchart_ooc"] = pbar, int(p.ooc.sum())
fig, ax = plt.subplots(figsize=(10, 3))
ax.plot(p.vdate, p.p, lw=.8, color=BLUE); ax.plot(p.vdate, p.ucl, color=RED, ls="--", lw=.8)
ax.plot(p.vdate, p.lcl, color=RED, ls="--", lw=.8); ax.axhline(pbar, color=GREY)
ax.scatter(p.vdate[p.ooc], p.p[p.ooc], color=RED, s=25, zorder=5)
ax.set(ylabel="Fraction", title=f"p-chart: share of admissions with LOS > {PRO} days (p-bar = {pbar:.3f})")
fig.tight_layout(); fig.savefig(FIG / "02_p_chart.png"); plt.close()

# ---------------------------------------------------------------- EWMA and CUSUM on daily mean LOS
x = g["mean"].values; mu0 = xbb; sx = np.std(g[ph1]["mean"], ddof=1)
lam, L = 0.2, 2.86
z = np.zeros_like(x); z[0] = mu0
for i in range(1, len(x)): z[i] = lam * x[i] + (1 - lam) * z[i - 1]
ew_lim = L * sx * np.sqrt(lam / (2 - lam))
k, h = 0.5 * sx, 4 * sx
cp = np.zeros_like(x); cm = np.zeros_like(x)
for i in range(1, len(x)):
    cp[i] = max(0, cp[i - 1] + x[i] - mu0 - k); cm[i] = max(0, cm[i - 1] + mu0 - k - x[i])
R["ewma_signals"] = int(((z > mu0 + ew_lim) | (z < mu0 - ew_lim)).sum())
R["cusum_signals"] = int(((cp > h) | (cm > h)).sum())
fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 4.6), sharex=True)
a1.plot(g.vdate, z, color=BLUE, lw=1); a1.axhline(mu0 + ew_lim, color=RED, ls="--", lw=.8)
a1.axhline(mu0 - ew_lim, color=RED, ls="--", lw=.8); a1.axhline(mu0, color=GREY)
a1.set(ylabel="EWMA of mean LOS", title="EWMA chart (lambda = 0.2): sensitive to small sustained shifts")
a2.plot(g.vdate, cp, color=BLUE, lw=1, label="C+ (increase)"); a2.plot(g.vdate, cm, color=ORANGE, lw=1, label="C- (decrease)")
a2.axhline(h, color=RED, ls="--", lw=.8); a2.set(ylabel="CUSUM", title="Tabular CUSUM (k = 0.5 sigma, h = 4 sigma)"); a2.legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG / "03_ewma_cusum.png"); plt.close()

# ---------------------------------------------------------------- ANOM across facilities
fac = d.groupby("facid").lengthofstay.agg(["mean", "std", "size"])
grand = d.lengthofstay.mean(); s_pool = np.sqrt(((fac["size"] - 1) * fac["std"] ** 2).sum() / (fac["size"] - 1).sum())
kf = len(fac); hcrit = stats.norm.ppf(1 - 0.01 / (2 * kf))          # Bonferroni approx, alpha = 0.01
fac["udl"] = grand + hcrit * s_pool * np.sqrt((kf - 1) / (kf * fac["size"]))
fac["ldl"] = grand - hcrit * s_pool * np.sqrt((kf - 1) / (kf * fac["size"]))
fac["signal"] = np.where(fac["mean"] > fac.udl, "above", np.where(fac["mean"] < fac.ldl, "below", "-"))
fac.round(3).to_csv(OUT / "anom_facilities.csv")
R["anom"] = fac[["mean", "size", "signal"]].round(3).to_dict(orient="index")
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.scatter(fac.index, fac["mean"], color=[RED if s != "-" else BLUE for s in fac.signal], s=50, zorder=5)
ax.plot(fac.index, fac.udl, "_", color=RED, ms=25, mew=2); ax.plot(fac.index, fac.ldl, "_", color=RED, ms=25, mew=2)
ax.axhline(grand, color=GREY); ax.set(ylabel="Mean LOS (days)", title="Analysis of Means: LOS by facility (alpha = 0.01)")
fig.tight_layout(); fig.savefig(FIG / "04_anom.png"); plt.close()

# ---------------------------------------------------------------- Shift-detection study (ARL)
rng = np.random.default_rng(1)
pool = e[e.vdate < "2012-07-01"].lengthofstay.values; nday = int(g["size"].median())
def days_to_detect(shift, method, reps=400, horizon=200):
    out = []
    ucl = xbb + 3 * sbar / (c4(nday) * np.sqrt(nday)); lcl = xbb - (ucl - xbb)
    for _ in range(reps):
        zz, c1, c2 = mu0, 0., 0.
        for t in range(1, horizon + 1):
            m = rng.choice(pool, nday).mean() + shift
            if method == "Shewhart X-bar": hit = m > ucl or m < lcl
            elif method == "EWMA":
                zz = lam * m + (1 - lam) * zz; hit = abs(zz - mu0) > ew_lim
            else:
                c1 = max(0, c1 + m - mu0 - k); c2 = max(0, c2 + mu0 - k - m); hit = c1 > h or c2 > h
            if hit: out.append(t); break
        else: out.append(horizon)
    return float(np.mean(out))
shifts = [0.0, 0.1, 0.2, 0.3, 0.5]
arl = pd.DataFrame({mth: [days_to_detect(s, mth) for s in shifts] for mth in ["Shewhart X-bar", "EWMA", "CUSUM"]}, index=shifts)
arl.index.name = "shift_days"; arl.round(1).to_csv(OUT / "detection_study.csv")
R["detection_days"] = arl.round(1).to_dict()
fig, ax = plt.subplots(figsize=(6, 3.4))
for c, col in zip(arl.columns, [GREY, BLUE, ORANGE]): ax.plot(arl.index[1:], arl[c].iloc[1:], "-o", color=col, label=c)
ax.set(xlabel="Increase in mean LOS (days)", ylabel="Avg days until signal", yscale="log",
       title="How fast does each chart catch a LOS increase?"); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG / "05_detection_study.png"); plt.close()

conv = lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o)
(OUT / "results.json").write_text(json.dumps(R, indent=2, default=conv))
print(json.dumps(R, indent=2, default=conv))
