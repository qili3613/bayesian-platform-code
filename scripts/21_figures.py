import csv, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "figures")
RES = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "axes.titlesize": 10,
                     "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "legend.fontsize": 8, "pdf.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False})

def save(fig, stem):
    fig.savefig(os.path.join(OUT, stem + ".pdf"), facecolor="white")
    fig.savefig(os.path.join(OUT, stem + "_preview.png"), dpi=200, facecolor="white")
    plt.close(fig)
    print("saved", stem)

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

METH = [("cc", "Concurrent only", "#000000", "o"),
        ("period", "Period adjustment", "#E69F00", "s"),
        ("spline", "Enrolment-time spline", "#CC79A7", "v"),
        ("calnb", "Full borrowing", "#56B4E9", "D"),
        ("w0.5_c0.05_w1", "Robust w 0.5", "#0072B2", "^"),
        ("w0.2_c0.05_w1", "Robust w 0.2", "#009E73", "P")]

fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.8, 5.2), gridspec_kw={"height_ratios": [1, 1.25]}, sharex=True)
arms = [("Control", 0, 36), ("A1", 0, 24), ("A2", 12, 36)]
for i, (nm, s, e) in enumerate(arms):
    y = 2 - i
    if nm == "Control":
        a1.barh(y, 12, left=0, height=0.5, color="#BBBBBB", edgecolor="black", lw=0.6, hatch="////")
        a1.barh(y, 24, left=12, height=0.5, color="#0072B2", edgecolor="black", lw=0.6)
    else:
        a1.barh(y, e - s, left=s, height=0.5, color="#E69F00" if nm == "A1" else "#009E73", edgecolor="black", lw=0.6)
    a1.barh(y, 6, left=e, height=0.5, color="white", edgecolor="black", lw=0.6, ls=":")
a1.set_yticks([2, 1, 0]); a1.set_yticklabels(["Control", "A1", "A2"])
a1.axvline(12, color="black", lw=0.8, ls="--")
a1.text(6, 2.42, "non-concurrent to A2", ha="center", fontsize=8)
a1.text(24, 2.42, "concurrent to A2", ha="center", fontsize=8)
a1.text(39, -0.42, "follow-up", ha="center", fontsize=8)
a1.set_ylim(-0.7, 2.75)
a1.set_title("A. Enrolment (solid) and follow-up of the last patients enrolled (dotted)", loc="left")
a1.spines["left"].set_visible(False); a1.tick_params(axis="y", length=0)

t = np.linspace(0, 42, 600)
def rate(t, amp, trend, base=1.5):
    return base * np.exp(amp * np.cos(2 * np.pi * (t - 0.5) / 12) + trend * t / 12)
a2.plot(t, rate(t, 0.25, -0.07), color="#0072B2", lw=1.4, label="Realistic (amplitude 0.25, trend −0.07 per year)")
a2.plot(t, rate(t, 0.40, -0.15), color="#D55E00", lw=1.4, ls="--", label="Stress (amplitude 0.40, trend −0.15 per year)")
a2.axvspan(0, 12, color="#BBBBBB", alpha=0.25, lw=0)
a2.axvline(12, color="black", lw=0.8, ls="--")
a2.set_ylabel("Control event rate per year")
a2.set_xlabel("Calendar month since the platform opened (month 0 = January)")
a2.set_xticks(range(0, 43, 6)); a2.set_xlim(0, 42); a2.set_ylim(0, 2.9)
a2.legend(frameon=False, loc="upper right")
a2.set_title("B. Control event rate over calendar time (before patient frailty and entry effect)", loc="left")
fig.tight_layout()
save(fig, "Fig1")

rows = read(os.path.join(RES, "fix_summary.csv"))
get = {(r["scen"], r["method"]): r for r in rows}
sets = [("Realistic setting", [("R2_real_shm30", -0.3), ("R0_real_null", 0.0), ("R1_real_sh30", 0.3)]),
        ("Stress setting", [("S0_stress_null", 0.0), ("S1_stress_sh30", 0.3), ("S2_stress_sh80", 0.8)])]
fig, axes = plt.subplots(2, 2, figsize=(6.8, 5.6))
off = np.linspace(-0.03, 0.03, len(METH))
for ri, (title, sc) in enumerate(sets):
    for k, (m, lab, col, mk) in enumerate(METH):
        xs = np.array([s for _, s in sc]) + off[k]
        b = [float(get[(s, m)]["bias"]) for s, _ in sc]
        bse = [1.96 * float(get[(s, m)]["bias_mcse"]) for s, _ in sc]
        r = [100 * float(get[(s, m)]["rej"]) for s, _ in sc]
        rse = [196 * float(get[(s, m)]["rej_mcse"]) for s, _ in sc]
        axes[ri, 0].errorbar(xs, b, yerr=bse, color=col, marker=mk, ms=4, lw=1, capsize=0, label=lab)
        axes[ri, 1].errorbar(xs, r, yerr=rse, color=col, marker=mk, ms=4, lw=1, capsize=0, label=lab)
    for ci in (0, 1):
        ax = axes[ri, ci]
        ax.set_xticks([s for _, s in sc])
        ax.axhline(0 if ci == 0 else 5, color="grey", lw=0.7, ls=":")
        ax.set_xlabel("Log shift in non-concurrent controls")
    axes[ri, 0].set_ylabel("Bias of log rate ratio")
    axes[ri, 1].set_ylabel("False-positive rate (%)")
    axes[ri, 0].set_title(f"{'AB'[ri]}. {title}: bias", loc="left")
    axes[ri, 1].set_title(f"{'CD'[ri]}. {title}: false positives", loc="left")
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=(0, 0.08, 1, 1))
save(fig, "Fig2")

ex = read(os.path.join(RES, "example_results.csv"))
reps = read(os.path.join(RES, "example_reps_summary.csv"))
EXM = [("cc", "Concurrent only"), ("period", "Period adjustment"), ("spline", "Enrolment-time spline"),
       ("calnb_full", "Full borrowing"), ("robust_w0.5", "Robust w 0.5"), ("robust_w0.2", "Robust w 0.2")]
VER = [("A_as_run", "Version A (as observed)", "#0072B2", "o"), ("B_prepandemic_old", "Version B (pre-pandemic shift)", "#D55E00", "s")]
fig, (f1, f2) = plt.subplots(1, 2, figsize=(6.8, 3.9), gridspec_kw={"width_ratios": [1.35, 1]})
truth = None
for vi, (v, vlab, col, mk) in enumerate(VER):
    for mi, (m, lab) in enumerate(EXM):
        r = next(x for x in ex if x["method"] == m and x["version"] == v)
        truth = float(r["truth"])
        y = len(EXM) - 1 - mi + (0.15 if vi == 0 else -0.15)
        rr, lo, hi = float(r["RR"]), float(r["RR_lo"]), float(r["RR_hi"])
        f1.plot([lo, hi], [y, y], color=col, lw=1.2)
        f1.plot(rr, y, marker=mk, color=col, ms=4.5, label=vlab if mi == 0 else None)
        if r["w_close"] not in ("NA", ""):
            f1.text(hi + 0.005, y, f"weight {float(r['w_close']):.2f}", va="center", fontsize=7, color=col)
f1.axvline(math.exp(truth), color="grey", lw=0.8, ls="--")
f1.set_xscale("log"); f1.set_xticks([0.65, 0.75, 0.85, 1.0]); f1.set_xticklabels(["0.65", "0.75", "0.85", "1.00"])
f1.minorticks_off(); f1.set_xlim(0.63, 1.12)
f1.set_yticks(range(len(EXM))); f1.set_yticklabels([lab for _, lab in EXM][::-1])
f1.set_xlabel("Rate ratio, late arm (A2) vs control (95% interval)")
f1.set_title("A. One generated dataset", loc="left")
for vi, (v, vlab, col, mk) in enumerate(VER):
    for mi, (m, lab) in enumerate(EXM):
        r = next(x for x in reps if x["method"] == m and x["version"] == v)
        y = len(EXM) - 1 - mi + (0.15 if vi == 0 else -0.15)
        f2.barh(y, float(r["bias"]), height=0.28, color=col)
f2.axvline(0, color="black", lw=0.7)
f2.set_yticks(range(len(EXM))); f2.set_yticklabels([])
f2.set_xlabel("Mean bias of log rate ratio")
f2.set_title("B. {:,} repetitions".format(int(float(reps[0]["n"]))), loc="left")
h, l = f1.get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=(0, 0.07, 1, 1))
save(fig, "Fig3")
