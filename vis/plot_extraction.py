import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("../data/extract.dat")
t      = data[:, 0]
phi_re = data[:, 1]
phi_im = data[:, 2]
mod    = data[:, 3]

fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)

axes[0].plot(t, phi_re, label=r"Re $\phi$")
axes[0].plot(t, phi_im, label=r"Im $\phi$")
# axes[0].plot(t, mod,    label=r"$|\phi|$", color="k", linewidth=1.5)
axes[0].set_ylabel(r"$\phi$")
axes[0].legend()
axes[0].grid(alpha=0.3)

A       = 10**-3
phase   = 0.0
omega_R = 0.5
omega_I = 0.001049

qnm = A * np.exp(-omega_I * t) * np.sin(omega_R * t + phase)

mask = mod > 0
axes[1].plot(t[mask], np.log(mod[mask]), color="k", label="simulation")
# axes[1].plot(t, np.log(np.abs(qnm) + 1e-300), color="r", linestyle="--",
#              label=rf"QNM $\omega={omega_R}-{omega_I}i$")
axes[1].set_ylabel(r"$\ln|\phi|$")
axes[1].set_xlabel(r"$t\ [M]$")
# axes[1].set_ylim(-15, -5)
axes[1].legend()
axes[1].grid(alpha=0.3)

fig.suptitle(r"Scalar field extraction")
plt.tight_layout()
# plt.savefig("../vis/extraction.png", dpi=150)
plt.show()
