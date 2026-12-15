"""
fig6_losa.py — α_surf(v) para cuatro tamaños de losa (D-012, D-013).

Fuente: tabla de resultados/superficie/hunter_lineal.log (columnas losa, h0, v, a_surf),
generada por scripts/hunter_lineal.py sobre las corridas recalculo_superficie/*.
La línea discontinua del panel (b) es el número de viajes de ida y vuelta de la onda
longitudinal por el espesor móvil durante el contacto, N_e = τ_c c_L/(2L) (criterio de Wu).
"""
import matplotlib.pyplot as plt
import numpy as np

from comun import ROOT, TINTA2, estilo, guardar, rampa, rotulo

LOG = ROOT / "resultados/superficie/hunter_lineal.log"
filas = {}
for ln in LOG.read_text().splitlines():
    s = ln.split()
    if len(s) >= 11 and "x" in s[0] and s[0][0].isdigit():
        try:
            filas.setdefault(s[0], []).append((float(s[2]), float(s[3]), float(s[8]), s[1]))
        except ValueError:
            pass
        if s[0] == "24x24x14" and len(filas[s[0]]) == 6:
            break
orden = ["8x8x6", "12x12x8", "16x16x10", "24x24x14"]
estilo()
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw=dict(wspace=0.28))
ref = {h: a for v, a, _, h in filas["24x24x14"]}
for L, c in zip(orden, rampa(4)):
    d = np.array([r[:3] for r in filas[L]])
    lab = L.replace("x", r"$\times$")
    ax[0].plot(d[:, 0], d[:, 1], "o-", color=c, ms=3.5, lw=0.9, label=lab)
    if L != "24x24x14":
        D = np.array([1 - a / ref[h] for v, a, _, h in filas[L]])
        ax[1].plot(d[:, 2], D, "o", color=c, ms=4, label=lab)
ax[0].set_xlabel(r"$v$ ($\sigma/\tau$)")
ax[0].set_ylabel(r"$\alpha_{\rm surf}$")
ax[0].legend(loc="upper left", title="losa (celdas)", title_fontsize=7)
rotulo(ax[0], "(a)", x=0.9, y=0.12)
ax[1].axhline(0, color=TINTA2, lw=0.6)
ax[1].set_xlabel(r"$N_e=\tau_c c_L/(2L)$")
ax[1].set_ylabel(r"$1-\alpha_{\rm surf}/\alpha_{\rm surf}^{24}$")
ax[1].legend(loc="upper left")
rotulo(ax[1], "(b)", x=0.9, y=0.12)
guardar(fig, "fig6_losa")
