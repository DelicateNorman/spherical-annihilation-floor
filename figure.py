"""Illustrate one failure of cumulative mass ordering. No proof by sampling."""

from independent import model, aperture
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

_, _, _, f, m = model(0.0)
_, _, _, g, n = model(0.02)
r = np.linspace(0.001, 1, 500)
b = np.linspace(0.01, 1, 250)
z = 1000 * (n(r) - m(r))
ratio = [aperture(g, x) / aperture(f, x) for x in b]
fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.2))
color = "#00685E"
for i, (ax, x, y) in enumerate(zip(axes, [r, b], [z, ratio])):
    ax.axhline(i, lw=0.8, color="#263c4c")
    ax.grid(alpha=0.22)
    ax.set_xlim(0, 1)
    ax.plot(x, y, color=color, lw=2.1)
    ax.set_xlabel(["Fractional radius  r", "Fractional aperture  b"][i])
    ax.set_ylabel([r"$10^3 (M_e - M_*)$", r"$J_b(\rho_e)/J_b(\rho_*)$"][i])
    ax.set_title(
        ["Mass difference", "Projected annihilation ratio"][i],
        loc="left",
        size=12,
        color="#16304A",
    )
axes[0].fill_between(r, z, 0, where=z < 0, color="#bb7149", alpha=0.4)
axes[1].set_ylim(0.99, max(ratio) + 0.01)
fig.tight_layout()
fig.savefig("crossing.png", dpi=180)
