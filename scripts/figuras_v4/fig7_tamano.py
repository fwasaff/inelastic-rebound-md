"""
fig7_tamano.py — Dependencia con el tamaño del cúmulo, losa 24x24x14 (D-015, D-017).

(a) α_TB(v) para N = 13, 55, 79, 87: media ± SEM sobre las orientaciones O01–O10 en las 4
alturas 18.64–58.6 (D-017; N = 79 con las corridas de D-016), y la orientación de referencia
(D-015) como línea discontinua del mismo color.
(b) N_c^ef en función de N, log-log, con la definición declarada en cada caso:
  referencia (D-015, P4): media ± SEM de N_c^ef por altura, con los dos ajustes declarados;
  orientaciones (D-017, P12): N_c^ef del ⟨f_ball⟩ (media por orientación de las 4 alturas,
  luego entre orientaciones), error por propagación.
Números idénticos a resultados/superficie/sweepN_S24.log y resultados/superficie/D017.log.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

from comun import D17, HS, ORI, S24, SWN, TINTA, TINTA2, estilo, guardar, particion, rampa, rotulo

NS = [13, 55, 79, 87]
REG2 = ["18.64", "28.15", "41.47", "58.6"]
KS = range(1, 11)


def ruta(N, h):
    return (S24 / f"S24_h{h}/bounce.dat") if N == 79 else (SWN / f"N{N}_h{h}/bounce.dat")


def ruta_o(N, k, h):
    return (ORI / f"O{k:02d}_h{h}/bounce.dat") if N == 79 else (D17 / f"C{N}_O{k:02d}_h{h}/bounce.dat")


def ajuste(N, y, sy):
    x, ly, s = np.log(N), np.log(y), sy / y
    W = 1 / s ** 2
    X = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(X.T @ (W[:, None] * X))
    c = C @ X.T @ (W * ly)
    r = ly - X @ c
    return c, np.sqrt(C[1, 1]), float(r @ (W * r)) / (len(x) - 2)


estilo()
T = {(N, h): particion(ruta(N, h), N) for N in NS for h in HS}
O = {(N, k, h): particion(ruta_o(N, k, h), N) for N in NS for k in KS for h in REG2}
cols, mks = rampa(4), ["v", "D", "o", "s"]

fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.5), gridspec_kw=dict(wspace=0.28))
for N, c, mk in zip(NS, cols, mks):
    ax[0].plot([T[N, h]["v"] for h in HS], [T[N, h]["a_TB"] for h in HS], color=c, lw=0.8, ls="--")
    v = [np.mean([O[N, k, h]["v"] for k in KS]) for h in REG2]
    y = np.array([[O[N, k, h]["a_TB"] for k in KS] for h in REG2])
    ax[0].errorbar(v, y.mean(1), y.std(1, ddof=1) / np.sqrt(len(KS)), marker=mk, color=c, ms=3.5,
                   lw=0.9, capsize=1.5, label=f"$N={N}$")
ax[0].axvspan(0.88, 1.75, color="0.93", lw=0, zorder=0)
ax[0].set_xlabel(r"$v$ ($\sigma/\tau$)")
ax[0].set_ylabel(r"$\alpha_{T_B}$")
ax[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, handlelength=1.5, columnspacing=1.0)
rotulo(ax[0], "(a)")

# referencia (D-015)
Nc = np.array([np.mean([T[N, h]["Nc"] for h in REG2]) for N in NS])
sN = np.array([np.std([T[N, h]["Nc"] for h in REG2], ddof=1) / 2 for N in NS])
# orientaciones (D-017)
Nco, sNo = [], []
for N in NS:
    fo = np.array([np.mean([O[N, k, h]["f"] for h in REG2]) for k in KS])
    fm, fs = fo.mean(), fo.std(ddof=1) / np.sqrt(len(fo))
    Nco.append((3 * N - 3) * (1 - fm) / (3 * fm))
    sNo.append((3 * N - 3) / (3 * fm ** 2) * fs)
Nco, sNo = np.array(Nco), np.array(sNo)
Na = np.array(NS, float)
for i, (N, c, mk) in enumerate(zip(NS, cols, mks)):
    ax[1].errorbar(N * 0.97, Nc[i], sN[i], marker=mk, color=c, mfc="none", ms=4, capsize=2, lw=0.9)
    ax[1].errorbar(N * 1.03, Nco[i], sNo[i], marker=mk, color=c, ms=4, capsize=2, lw=0.9)
xx = np.linspace(11, 100, 50)
(c1, b1), se1, _ = ajuste(Na, Nc, sN)
(c2, b2), se2, _ = ajuste(Na[1:], Nc[1:], sN[1:])
(c3, b3), se3, chi3 = ajuste(Na, Nco, sNo)
ax[1].plot(xx, np.exp(c1) * xx ** b1, color=TINTA2, lw=0.7, ls="--")
ax[1].text(0.97, 0.20, rf"abiertos, referencia: $\beta={b1:.2f}\pm{se1:.2f}$",
           transform=ax[1].transAxes, ha="right", va="bottom", fontsize=7, color=TINTA2)
ax[1].text(0.97, 0.11, rf"llenos, 10 orientaciones: $\beta={b3:+.2f}\pm{se3:.2f}$",
           transform=ax[1].transAxes, ha="right", va="bottom", fontsize=7, color=TINTA)
ax[1].text(0.97, 0.03, rf"($\chi^2/\nu={chi3:.1f}$: no es una ley de potencia)",
           transform=ax[1].transAxes, ha="right", va="bottom", fontsize=7, color=TINTA)
ax[1].set_xscale("log"); ax[1].set_yscale("log")
ax[1].set_xticks([13, 20, 55, 87]); ax[1].set_xticklabels(["13", "20", "55", "87"])
ax[1].set_yticks([3, 10, 30, 100, 300, 1000]); ax[1].set_yticklabels(["3", "10", "30", "100", "300", "1000"])
ax[1].set_ylim(3, 1500)
ax[1].xaxis.set_minor_formatter(NullFormatter()); ax[1].yaxis.set_minor_formatter(NullFormatter())
ax[1].set_xlabel(r"$N$")
ax[1].set_ylabel(r"$N_c^{\rm ef}$ (régimen II)")
rotulo(ax[1], "(b)")
print("referencia beta", round(b1, 3), round(se1, 3), round(b2, 3), round(se2, 3), "Nc", Nc.round(1), sN.round(1))
print("orientaciones beta", round(b3, 3), round(se3, 3), "chi2/nu", round(chi3, 2), "Nc", Nco.round(1), sNo.round(1))
guardar(fig, "fig7_tamano")
