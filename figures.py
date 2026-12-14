"""Draw external validation results without exporting individual records."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from lifelines import KaplanMeierFitter
import numpy as np


def draw(test, groups, cal, performance, out):
    ink, teal, rust, grey = "#152f49", "#007b72", "#be4c23", "#51677a"
    plt.rcParams.update({"text.color": ink, "axes.labelcolor": grey, "xtick.color": grey,
                         "ytick.color": grey, "svg.fonttype": "none", "svg.hashsalt": "gbsg"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 5.9))
    fig.subplots_adjust(top=.72, left=.08, right=.97, bottom=.29, wspace=.34)
    fig.text(.04, .91, "Breast cancer recurrence or death", size=21, weight="bold")
    fig.text(.04, .845, f"GBSG external validation   /   {len(test)} patients   /   Clinical model with hormone receptors",
             color=grey, size=12)
    a.set_title("Recurrence-free survival", loc="left", weight="bold", pad=14)
    b.set_title("Three-year event risk", loc="left", weight="bold", pad=14)
    b.plot([0, .8], [0, .8], "--", color="#91a0b0", lw=1.3)
    b.text(.39, .69, "Perfect agreement", color=grey, size=9)
    colors = [teal, ink, rust]
    for i, (label, color) in enumerate(zip(["Lower", "Middle", "Higher"], colors), 1):
        frame = test[groups == i]
        km = KaplanMeierFitter().fit(frame.days, frame.event)
        t = np.arange(0, 1461)
        a.step(t / 365, km.predict(t), where="post", color=color, lw=2)
        r = cal[(cal.model == "Receptors") & (cal.group == i)].iloc[0]
        b.vlines(r.predicted, r.lower, r.upper, color=color, lw=2)
        b.scatter(r.predicted, r.observed, color=color, s=65, zorder=4)
        b.annotate(label, (r.predicted, r.observed), xytext=(9, -3),
                   textcoords="offset points", color=color, weight="bold", fontsize=9)
        y = .171 - .043*i
        fig.text(.015, y, label, color=color, fontsize=9)
        for year in range(5):
            fig.text(.08 + year*.095, y, str((frame.days >= year*365).sum()),
                     color=color, ha="center", fontsize=9)
    a.set(xlim=(0, 4), ylim=(0, 1.03), xticks=range(5), xlabel="Years from baseline")
    b.set(xlim=(0, .8), ylim=(0, .8), xlabel="Mean predicted risk", ylabel="Kaplan–Meier estimate")
    b.xaxis.set_major_formatter(PercentFormatter(1))
    b.set_xticks(np.arange(0, .81, .2))
    for ax in (a, b):
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.grid(axis="y", color="#e2e8ed")
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=5)
    fig.text(.015, .171, "At risk by year", weight="bold", fontsize=9)
    gap = performance.iloc[2]
    fig.text(.59, .151, f"C-index change with receptors   {gap.estimate:+.3f}", weight="bold", fontsize=11)
    fig.text(.59, .101, f"95% paired bootstrap interval   {gap.low:+.3f} to {gap.high:+.3f}", color=grey)
    fig.text(.59, .04, "Vertical lines show 95% intervals for observed risk.", size=9, color=grey)
    fig.savefig(out / "validation.svg", metadata={"Date": None})
    fig.savefig(out / "validation.png", dpi=110)
    plt.close(fig)
