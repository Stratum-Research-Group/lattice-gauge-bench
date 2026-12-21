import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# his numbers, 4x32^3, beta_c = 2.2986, 2000 configurations each
beta = np.array([2.50, 2.40, 2.35, 2.32])
tred = np.array([0.6598, 0.2901, 0.1377, 0.0552])
chi  = np.array([0.8434, 1.2294, 2.0260, 4.6150])
chi_e= np.array([0.0263, 0.0388, 0.0929, 0.3528])
tau  = np.array([0.58, 0.73, 1.12, 3.45])
xi   = np.array([1.380, 1.644, 2.259, 2.949])
xi_e = np.array([0.363, 0.311, 0.304, 0.364])

nconf = 2000
nind = nconf / (2*tau)
m = 1.0/xi
m_e = xi_e/xi**2

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,
                     "axes.edgecolor":"#444444","axes.linewidth":0.8})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

# colour = reliability, size = independent configurations
cmap = plt.get_cmap("cividis")
sizes = 40 + 300*(nind/nind.max())

sc = ax1.scatter(beta, m, c=tau, cmap=cmap, s=sizes, edgecolor="white",
                 linewidth=1.2, zorder=3)
ax1.errorbar(beta, m, yerr=m_e, fmt="none", ecolor="#999999", elinewidth=1.2,
             capsize=3, zorder=2)
for b, mm, n in zip(beta, m, nind):
    ax1.annotate(f"{n:.0f}", (b, mm), textcoords="offset points", xytext=(0, 12),
                 ha="center", fontsize=8, color="#555555")
ax1.plot(beta, m, color="#cccccc", lw=1, zorder=1)
ax1.set_xlabel("lattice coupling $\\beta$")
ax1.set_ylabel("gap proxy  $m = 1/\\xi$   (lattice units)")
ax1.set_title("The gap falls toward the transition, and the point that\nmatters most is the least reliable", fontsize=12, loc="left")
ax1.invert_xaxis()
cb = fig.colorbar(sc, ax=ax1, pad=0.02)
cb.set_label("autocorrelation time $\\tau$")
ax1.text(0.02, 0.06, "labels: independent configurations of 2000\nmarker area scales with the same",
         transform=ax1.transAxes, fontsize=8, color="#666666")
for s in ("top","right"): ax1.spines[s].set_visible(False)

# chi_sub panel
sc2 = ax2.scatter(beta, chi, c=tau, cmap=cmap, s=sizes, edgecolor="white",
                  linewidth=1.2, zorder=3)
ax2.errorbar(beta, chi, yerr=chi_e, fmt="none", ecolor="#999999", elinewidth=1.2,
             capsize=3, zorder=2)
ax2.plot(beta, chi, color="#cccccc", lw=1, zorder=1)
ax2.set_xlabel("lattice coupling $\\beta$")
ax2.set_ylabel("$\\chi_{sub}$")
ax2.set_title("$\\chi_{sub}$ is still rising at 2.32, so the peak is\nat or below it and no $\\nu$ can be fitted", fontsize=12, loc="left")
ax2.invert_xaxis()
ax2.axvspan(2.24, 2.32, color="#f0e6d2", alpha=0.6, zorder=0)
ax2.annotate("peak somewhere in here,\nnot measured", xy=(2.28, 3.2), fontsize=9,
             color="#8a6d3b", ha="center")
for s in ("top","right"): ax2.spines[s].set_visible(False)

fig.tight_layout()
out = sys.argv[1] if len(sys.argv) > 1 else "mass-gap-map.png"
fig.savefig(out, dpi=300, facecolor="white")
print(f"wrote {out}")
print("wrote /downloads/mass-gap-map.png")
print("m =", np.round(m,3), " n_ind =", np.round(nind,0))
