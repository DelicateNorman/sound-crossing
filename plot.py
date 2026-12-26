"""Finite sign diagnostics only. The figure is not an interval certificate."""

import matplotlib.pyplot as plt
import numpy as np

data = np.genfromtxt("results.csv", delimiter=",", names=True)
d = data["d"]
gap = data["gap"]
fig, (left, right) = plt.subplots(
    1, 2, figsize=(8, 3.5), gridspec_kw={"width_ratios": [1.3, 1]}
)
fig.subplots_adjust(left=0.1, right=0.97, top=0.78, bottom=0.20, wspace=0.39)
ink = "#162f4c"
a = "#ad490f"
b = "#056457"
fig.suptitle(
    "Static contribution minus sound",
    x=0.04,
    ha="left",
    y=0.985,
    weight="bold",
    fontsize=15,
    color=ink,
)
for ax, sel, title in [
    (left, d <= 60, "A    Low and intermediate dimensions"),
    (right, (d >= 43) & (d <= 48), "B    Near the crossing"),
]:
    ax.set_title(title, loc="left", fontsize=10, color=ink, weight="bold", pad=9)
    ax.axhline(0, color=ink, lw=1)
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", lw=0.6, color="#e4ebef")
    ax.tick_params(length=0, labelsize=8, labelcolor=ink)
    ax.set_axisbelow(True)
    ax.set_xlabel("Boundary dimension  $d$", fontsize=10, labelpad=7, color=ink)
    ax.set_xlim(min(d[sel]) - 1, max(d[sel]) + 1)
    if ax is left:
        ax.set_xticks([4, 15, 30, 45, 60])
        ax.set_ylabel("$R_0-\\Delta R$", fontsize=11, color=ink)
        ax.scatter(d[sel], gap[sel], c=np.where(gap[sel] > 0, b, a), s=11, zorder=3)
    else:
        ax.set_xticks(range(43, 49))
        ax.set_ylim(-0.055, 0.046)
        ax.bar(d[sel], gap[sel], color=np.where(gap[sel] > 0, b, a), width=0.65)
        for k, off in [(45, -0.020), (46, 0.011)]:
            ax.text(
                k + (0.36 if k == 45 else -0.36),
                off,
                f"{gap[d == k][0]:+.5f}".replace("-", "−"),
                ha="center",
                va="center",
                fontsize=9,
                color=ink,
            )
fig.savefig("gap.png", dpi=220, bbox_inches="tight", pad_inches=0.11)
