"""
fig4_contacto.py — Fuerza de contacto fina (D-014, D-017) y su escala con v.

(a) F_z(t) directa superficie->cúmulo, cada paso (0.005 τ), para las 6 velocidades en la
orientación de referencia, con t medido desde el primer instante con F > 0.5 ε/σ.
(b) F_z(t) a v ≈ 2.0 en la referencia y en las tres orientaciones típicas (O11, O20, O09).
(c) F_max(v) log-log: referencia (1.59 ± 0.13) y las tres orientaciones de D-017, cada una con
su ajuste de potencia no ponderado (regla P10), y la pendiente de Hertz 6/5.
Datos: fuerza_fina/S24f_h*/ y D017/B{kk}_h*/ ({bounce.dat, fuerza_fina.dat}).
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

from comun import D17, FINA, HS, ORIENT, TINTA, TINTA2, cargar, estilo, guardar, particion, rampa, rotulo


def serie(base):
    """[(v, t - t_c, F)] para las 6 alturas."""
    out = []
    for h in HS:
        p = particion(base(h) / "bounce.dat")
        f = cargar(base(h) / "fuerza_fina.dat")
        t, F = f[:, 0], f[:, 6]
        out.append((p["v"], t - t[np.argmax(F > 0.5)], F))
    return out


def potencia(v, y):
    X = np.vstack([np.ones_like(v), np.log(v)]).T
    c, *_ = np.linalg.lstsq(X, np.log(y), rcond=None)
    r = np.log(y) - X @ c
    return c, np.sqrt(r @ r / (len(v) - 2) * np.linalg.inv(X.T @ X)[1, 1])


estilo()
ref = serie(lambda h: FINA / f"S24f_h{h}")
ori = {k: serie(lambda h, k=k: D17 / f"B{k[1:]}_h{h}") for k in ORIENT}

fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.3), gridspec_kw=dict(width_ratios=[1.25, 1, 1], wspace=0.34))
for (v, t, F), c in zip(ref, rampa(len(HS))):
    ax[0].plot(t, F, color=c, lw=0.7, label=f"{v:.2f}")
ax[0].set_xlim(-0.5, 9)
ax[0].set_ylim(-5, 225)
ax[0].set_xlabel(r"$t-t_c$ ($\tau$)")
ax[0].set_ylabel(r"$F_z$ ($\varepsilon/\sigma$)")
ax[0].legend(title=r"$v$ ($\sigma/\tau$)", title_fontsize=7, loc="center right", ncol=2)
rotulo(ax[0], "(a) referencia")

v, t, F = ref[-1]
ax[1].plot(t, F, color=TINTA, lw=0.8, label="referencia")
for k, (col, mk, lab) in ORIENT.items():
    _, t, F = ori[k][-1]
    ax[1].plot(t, F, color=col, lw=0.8, label=k)
ax[1].set_xlim(-0.5, 7)
ax[1].set_ylim(-5, 260)
ax[1].set_xlabel(r"$t-t_c$ ($\tau$)")
ax[1].legend(loc="center right", handlelength=1.2)
rotulo(ax[1], "(b)")
ax[1].text(0.97, 0.95, rf"$v={v:.2f}\,\sigma/\tau$", transform=ax[1].transAxes, ha="right", va="top", fontsize=7)

vv = np.linspace(0.62, 2.15, 50)
v = np.array([s[0] for s in ref]); Fm = np.array([s[2].max() for s in ref])
c, se = potencia(v, Fm)
ax[2].loglog(v, Fm, "o", color=TINTA, mfc="none", ms=4)
ax[2].loglog(vv, np.exp(c[0]) * vv ** c[1], color=TINTA, lw=0.8)
txt = [(r"ref.", c[1], se, TINTA)]
for k, (col, mk, lab) in ORIENT.items():
    vk = np.array([s[0] for s in ori[k]]); Fk = np.array([s[2].max() for s in ori[k]])
    ck, sk = potencia(vk, Fk)
    ax[2].loglog(vk, Fk, mk, color=col, ms=3.5)
    ax[2].loglog(vv, np.exp(ck[0]) * vv ** ck[1], color=col, lw=0.8)
    txt.append((k, ck[1], sk, col))
    print(f"{k}: F_max ~ v^{ck[1]:.3f} +- {sk:.3f}")
ax[2].loglog(vv, 30 * (vv / 0.67) ** 1.2, color=TINTA2, lw=0.8, ls="--")
ax[2].text(0.97, 0.03, r"Hertz: $v^{6/5}$ (discontinua)", transform=ax[2].transAxes, ha="right", fontsize=7, color=TINTA2)
for i, (k, s_, e_, col) in enumerate(txt):
    ax[2].text(0.97, 0.36 - 0.08 * i, rf"{k}: $v^{{{s_:.2f}\pm{e_:.2f}}}$", transform=ax[2].transAxes, ha="right",
               fontsize=7, color=col if col != ORIENT["O20"][0] else "#9a6700")
ax[2].set_xlabel(r"$v$ ($\sigma/\tau$)")
ax[2].set_ylabel(r"$F_{\max}$ ($\varepsilon/\sigma$)")
ax[2].set_xticks([0.7, 1, 1.5, 2]); ax[2].set_xticklabels(["0.7", "1", "1.5", "2"])
ax[2].set_yticks([20, 50, 100, 200]); ax[2].set_yticklabels(["20", "50", "100", "200"])
ax[2].set_ylim(12, 300)
ax[2].xaxis.set_minor_formatter(NullFormatter()); ax[2].yaxis.set_minor_formatter(NullFormatter())
rotulo(ax[2], "(c)")
print(f"referencia: F_max ~ v^{c[1]:.3f} +- {se:.3f}")
guardar(fig, "fig4_contacto")
