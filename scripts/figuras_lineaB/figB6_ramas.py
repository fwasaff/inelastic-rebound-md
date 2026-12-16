"""figB6_ramas.py — Reparto de la potencia k–ω por rama (K1, regla R4) contra v.

Sectores de ω/k: R = [0.9 c_R, (c_R+c_T)/2), T, L y «otro». Fuente: kw_superficie.log.
"""
import numpy as np
import matplotlib.pyplot as plt
from comun_b import estilo, rotulo, guardar, leer_k1, COL1, CORR, AZUL, BERM, VERDE, GRIS

estilo()
_, ramas = leer_k1()
fig, ax = plt.subplots(2, 1, figsize=(COL1, 3.6), sharex=True)
serie = [(0, "Rayleigh", AZUL, "o"), (1, "T", BERM, "s"), (2, "L", VERDE, "^"), (3, "otro", GRIS, "D")]
from comun import separar
for a, d, lab, yr in zip(ax, ("100", "110"), ("(a) [100]", "(b) [110]"), (0.95, 0.58)):
    v = np.array([ramas[d][r][0] for r in CORR])
    fin = [ramas[d][CORR[-1]][1 + j] for j, *_ in serie]
    ye = separar(fin, 0.055)
    for (j, nom, c, mk), yy in zip(serie, ye):
        y = np.array([ramas[d][r][1 + j] for r in CORR])
        a.plot(v, y, mk + "-", color=c, ms=3, lw=0.8)
        a.text(2.74, yy, nom, fontsize=6.5, color=c, va="center", ha="left")
    a.axvspan(1.67, 2.8, color="0.92", lw=0)
    a.set_ylabel("fracción de potencia")
    a.set_ylim(0, 0.82)
    rotulo(a, lab, y=yr)
ax[0].text(2.2, 0.75, "bola caliente", fontsize=6.5, color="0.4", ha="center")
ax[1].set_xlabel(r"$v$ [$\sigma/\tau$]")
ax[1].set_xlim(0.45, 3.05)
for a in ax:
    a.minorticks_off()
fig.tight_layout(h_pad=0.3)
guardar(fig, "figB6_ramas")
