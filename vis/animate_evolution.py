import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation

FPS = 28

data  = np.loadtxt("../data/evolution.dat")
rstar = np.loadtxt("../data/x.dat")
times = np.loadtxt("../data/time.dat")

N_frames = data.shape[0]
tmax     = times[-1]

log_data = np.log(np.abs(data) + 1e-300)
vmax     = np.max(np.abs(data)) or 1.0
lmax     = np.max(log_data[np.isfinite(log_data)])
lmin     = lmax - 30

fig, (ax_lin, ax_log) = plt.subplots(2, 1, figsize=(10, 7), sharex=True)

line_lin, = ax_lin.plot(rstar, data[0],     color="purple", lw=1.0)
line_log, = ax_log.plot(rstar, log_data[0], color="purple", lw=1.0)

ax_lin.set_xlim(rstar[0], rstar[-1])
ax_lin.set_ylim(-vmax * 1.1, vmax * 1.1)
ax_lin.set_ylabel(r"Re $\phi$")
ax_lin.grid(alpha=0.3)

ax_log.set_xlim(rstar[0], rstar[-1])
ax_log.set_ylim(lmin, lmax * 1.05)
ax_log.set_ylabel(r"$\ln|\,\mathrm{Re}\,\phi|$")
ax_log.set_xlabel(r"$r^*\ [M]$")
ax_log.grid(alpha=0.3)

title = ax_lin.set_title(f"t = {times[0]:.1f} / {tmax:.1f}")

def update(frame):
    line_lin.set_ydata(data[frame])
    line_log.set_ydata(log_data[frame])
    title.set_text(f"t = {times[frame]:.1f} / {tmax:.1f}")
    return line_lin, line_log, title

ani = animation.FuncAnimation(
    fig, update, frames=N_frames, interval=1000 / FPS, blit=False
)

plt.tight_layout()
# ani.save("../vis/evolution.mp4", fps=FPS, writer="ffmpeg")
plt.show()
