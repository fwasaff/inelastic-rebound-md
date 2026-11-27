"""Figuras de la presentación de avance (noviembre 2026) para Gonzalo.

Los números se copian de los logs versionados (no se recalcula nada):
  - resultados/superficie/recalculo_superficie.log   (fig_superficie_tamano)
  - docs/bitacora/00_pregunta_activa.md, tabla 2026-10-12, y
    resultados/superficie/eco_vertical.log            (fig_tau_th)
Uso: python3 generar_figuras.py   (escribe en ./figuras/)
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).parent / "figuras"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                     "axes.spines.right": False})

# --- 1. alpha_surf y N_c^ef vs tamaño de superficie (recalculo_superficie.log)
v886 = np.array([0.677, 0.946, 1.161, 1.474, 1.721, 2.027])
a886 = np.array([0.070, 0.077, 0.066, 0.078, 0.098, 0.156])
nc886 = np.array([71.0, 14.3, 8.2, 11.7, 14.6, 24.5])
v16 = np.array([0.671, 0.923, 1.159, 1.425, 1.711, 2.003])
a16 = np.array([0.079, 0.116, 0.116, 0.136, 0.157, 0.215])
nc16 = np.array([96.4, 26.3, 19.1, 24.5, 25.5, 35.7])
v24 = np.array([0.922, 2.006])
a24 = np.array([0.127, 0.217])
nc24 = np.array([28.1, 35.9])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))
for v, a, lab, m, c in [(v886, a886, r"$8\times8\times6$ (manuscrito)", "o", "#999999"),
                        (v16, a16, r"$16\times16\times10$", "s", "#1f6fb4"),
                        (v24, a24, r"$24\times24\times14$", "D", "#c0392b")]:
    ax1.plot(v, a, marker=m, color=c, label=lab, ms=6,
             lw=0 if len(v) < 3 else 1.5)
ax1.set_xlabel(r"$v_{\rm imp}$  [$\sigma/\tau$]")
ax1.set_ylabel(r"$\alpha_{\rm surf}$")
ax1.set_title(r"$\alpha_{\rm surf}$ sube 0.04–0.06 con la losa grande")
ax1.legend(frameon=False, fontsize=9)

m = v886 > 0.9
ax2.plot(v886[m], nc886[m], "o-", color="#999999", label=r"$8\times8\times6$")
ax2.plot(v16[1:], nc16[1:], "s-", color="#1f6fb4", label=r"$16\times16\times10$")
ax2.plot(v24, nc24, "D", color="#c0392b", ms=7, label=r"$24\times24\times14$")
ax2.axhspan(25 - 8, 25 + 8, color="#2e8b57", alpha=0.12)
ax2.axhline(25, color="#2e8b57", ls="--", lw=1)
ax2.text(1.55, 31, r"publicado $25\pm8$", color="#2e8b57", fontsize=9)
ax2.set_xlabel(r"$v_{\rm imp}$  [$\sigma/\tau$]")
ax2.set_ylabel(r"$N_c^{\rm ef}$")
ax2.set_title(r"$N_c^{\rm ef}$ no es constante: 19 → 36")
ax2.legend(frameon=False, fontsize=9, loc="upper left")
fig.tight_layout()
fig.savefig(OUT / "fig_superficie_tamano.pdf")
plt.close(fig)

# --- 2. tau_th(v), 7 velocidades (tabla 2026-10-12) y ajuste tau = A eps^-b
v = np.array([0.597, 0.849, 1.140, 1.672, 1.986, 2.346, 2.667])
tau = np.array([2.43, 2.47, 1.76, 1.29, 1.22, 1.15, 1.18])
err = np.array([0.21, 0.52, 0.24, 0.12, 0.11, 0.11, 0.13])
A, b = 1.84, 0.275
eps = v**2 / np.median(v**2)  # misma forma funcional; la normalización solo fija A
# Se reajusta A en la normalización usada aquí (el exponente b es el del log).
A_loc = np.exp(np.average(np.log(tau) + b * np.log(eps), weights=1 / err**2))

fig, ax = plt.subplots(figsize=(5.6, 3.8))
ax.errorbar(v, tau, yerr=err, fmt="o", color="#1f6fb4", capsize=3,
            label=r"$\tau_{\rm th}$ medido (primer cruce)")
vv = np.linspace(0.55, 2.75, 200)
ax.plot(vv, A_loc * (vv**2 / np.median(v**2)) ** (-b), color="#c0392b",
        label=r"$\tau = A\,\varepsilon^{-b}$, $b = 0.275\pm0.037$")
ax.axvspan(1.67, 1.99, color="#f39c12", alpha=0.15)
ax.text(1.70, 2.75, "bola se\nfunde", fontsize=9, color="#b9770e")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xticks([0.6, 1, 1.5, 2, 2.5]); ax.set_xticklabels(["0.6", "1", "1.5", "2", "2.5"])
ax.set_yticks([1, 1.5, 2, 3]); ax.set_yticklabels(["1", "1.5", "2", "3"])
ax.set_xlabel(r"$v_{\rm imp}$  [$\sigma/\tau$]")
ax.set_ylabel(r"$\tau_{\rm th}$  [$\tau$]")
ax.legend(frameon=False, fontsize=9, loc="lower left")
fig.tight_layout()
fig.savefig(OUT / "fig_tau_th.pdf")
plt.close(fig)
print("ok:", sorted(p.name for p in OUT.iterdir()))
