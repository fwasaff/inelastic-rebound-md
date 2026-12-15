"""
fig7_tamano.py — Dependencia con el tamaño del cúmulo, losa 24x24x14 (D-015).

(a) α_TB(v) para N = 13, 55, 79, 87. (b) N_c^ef (media ± SEM sobre las 4 alturas
18.64–58.6, como en P4) en función de N, log-log, con los dos ajustes declarados
(principal: 4 N; secundario: sin N = 13). Números idénticos a resultados/superficie/sweepN_S24.log.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

from comun import HS, S24, SWN, TINTA2, estilo, guardar, particion, rampa, rotulo

NS = [13, 55, 79, 87]
REG2 = ["18.64", "28.15", "41.47", "58.6"]


def ruta(N, h):
    return (S24 / f"S24_h{h}/bounce.dat") if N == 79 else (SWN / f"N{N}_h{h}/bounce.dat")


def ajuste(N, y, sy):
    x, ly, s = np.log(N), np.log(y), sy / y
    W = 1 / s ** 2
    X = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(X.T @ (W[:, None] * X))
    return C @ X.T @ (W * ly), np.sqrt(C[1, 1])


estilo()
T = {(N, h): particion(ruta(N, h), N) for N in NS for h in HS}
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw=dict(wspace=0.28))
mks = ["v", "D", "o", "s"]
for N, c, mk in zip(NS, rampa(4), mks):
    v = [T[N, h]["v"] for h in HS]
    y = [T[N, h]["a_TB"] for h in HS]
    ax[0].plot(v, y, marker=mk, color=c, ms=3.5, lw=0.9, label=f"$N={N}$")
ax[0].axvspan(0.88, 1.75, color="0.93", lw=0, zorder=0)
ax[0].set_xlabel(r"$v$ ($\sigma/\tau$)")
ax[0].set_ylabel(r"$\alpha_{T_B}$")
ax[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, handlelength=1.5, columnspacing=1.0)
rotulo(ax[0], "(a)", x=0.9, y=0.12)

Nc = np.array([np.mean([T[N, h]["Nc"] for h in REG2]) for N in NS])
sN = np.array([np.std([T[N, h]["Nc"] for h in REG2], ddof=1) / 2 for N in NS])
Na = np.array(NS, float)
for N, y, s, c, mk in zip(NS, Nc, sN, rampa(4), mks):
    ax[1].errorbar(N, y, s, marker=mk, color=c, ms=4, capsize=2, lw=0.9)
xx = np.linspace(11, 100, 50)
(c1, b1), se1 = ajuste(Na, Nc, sN)
(c2, b2), se2 = ajuste(Na[1:], Nc[1:], sN[1:])
ax[1].plot(xx, np.exp(c1) * xx ** b1, color="k", lw=0.8)
ax[1].plot(xx[xx > 45], np.exp(c2) * xx[xx > 45] ** b2, color=TINTA2, lw=0.8, ls="--")
ax[1].text(14, 60, rf"$\beta={b1:.2f}\pm{se1:.2f}$ (4 tamaños)", fontsize=7)
ax[1].text(14, 30, rf"$\beta={b2:.2f}\pm{se2:.2f}$ (sin $N=13$)", fontsize=7, color=TINTA2)
ax[1].set_xscale("log"); ax[1].set_yscale("log")
ax[1].set_xticks([13, 20, 55, 87]); ax[1].set_xticklabels(["13", "20", "55", "87"])
ax[1].set_yticks([10, 30, 100, 300, 1000]); ax[1].set_yticklabels(["10", "30", "100", "300", "1000"])
ax[1].xaxis.set_minor_formatter(NullFormatter()); ax[1].yaxis.set_minor_formatter(NullFormatter())
ax[1].set_xlabel(r"$N$")
ax[1].set_ylabel(r"$N_c^{\rm ef}$ (régimen II)")
rotulo(ax[1], "(b)", x=0.9)
print("beta", b1, se1, b2, se2, "Nc", Nc.round(1), sN.round(1))
guardar(fig, "fig7_tamano")
