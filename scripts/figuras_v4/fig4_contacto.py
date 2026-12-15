"""
fig4_contacto.py — Fuerza de contacto fina (D-014) y su escala con v.

(a) F_z(t) directa superficie->cúmulo, cada paso (0.005 τ), para las 6 velocidades, con t
medido desde el primer instante con F > 0.5 ε/σ. (b) F_max(v) log-log con el ajuste de
potencia (exploratorio de D-014: 1.59 ± 0.13) y la pendiente de Hertz 6/5 de referencia.
Datos: fuerza_fina/S24f_h*/{bounce.dat,fuerza_fina.dat}.
"""
import matplotlib.pyplot as plt
import numpy as np

from comun import FINA, HS, TINTA2, cargar, estilo, guardar, particion, rampa, rotulo

estilo()
cols = rampa(len(HS))
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=0.28))
v, Fm = [], []
for h, c in zip(HS, cols):
    p = particion(FINA / f"S24f_h{h}/bounce.dat")
    f = cargar(FINA / f"S24f_h{h}/fuerza_fina.dat")
    t, F = f[:, 0], f[:, 6]
    t0 = t[np.argmax(F > 0.5)]
    ax[0].plot(t - t0, F, color=c, lw=0.7, label=f"{p['v']:.2f}")
    v.append(p["v"]); Fm.append(F.max())
v, Fm = np.array(v), np.array(Fm)
ax[0].set_xlim(-0.5, 9)
ax[0].set_ylim(-5, 225)
ax[0].set_xlabel(r"$t-t_c$ ($\tau$)")
ax[0].set_ylabel(r"$F_z$ ($\varepsilon/\sigma$)")
ax[0].legend(title=r"$v$ ($\sigma/\tau$)", title_fontsize=7, loc="upper right", ncol=2)
rotulo(ax[0], "(a)")

X = np.vstack([np.ones_like(v), np.log(v)]).T
c, *_ = np.linalg.lstsq(X, np.log(Fm), rcond=None)
r = np.log(Fm) - X @ c
se = np.sqrt(r @ r / (len(v) - 2) * np.linalg.inv(X.T @ X)[1, 1])
vv = np.linspace(0.6, 2.2, 50)
ax[1].loglog(v, Fm, "o", color="k", mfc="none", ms=4)
ax[1].loglog(vv, np.exp(c[0]) * vv ** c[1], color="k", lw=0.8)
ax[1].loglog(vv, Fm[0] * (vv / v[0]) ** 1.2, color=TINTA2, lw=0.8, ls="--")
ax[1].text(1.0, 150, rf"$v^{{{c[1]:.2f}\pm{se:.2f}}}$", fontsize=7)
ax[1].text(1.45, 62, r"Hertz $v^{6/5}$", fontsize=7, color=TINTA2)
ax[1].set_xlabel(r"$v$ ($\sigma/\tau$)")
ax[1].set_ylabel(r"$F_{\max}$ ($\varepsilon/\sigma$)")
ax[1].set_xticks([0.7, 1, 1.5, 2]); ax[1].set_xticklabels(["0.7", "1", "1.5", "2"])
ax[1].set_yticks([40, 100, 200]); ax[1].set_yticklabels(["40", "100", "200"])
from matplotlib.ticker import NullFormatter
ax[1].xaxis.set_minor_formatter(NullFormatter()); ax[1].yaxis.set_minor_formatter(NullFormatter())
rotulo(ax[1], "(b)")
print(f"F_max ~ v^{c[1]:.3f} +- {se:.3f}")
guardar(fig, "fig4_contacto")
