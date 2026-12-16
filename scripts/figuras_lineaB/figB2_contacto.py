"""figB2_contacto.py — Lo de octubre: la fuente se acorta igual que τ_th (P1, D-003, D-009).

(a) Fuerza de contacto normalizada y reescalada por τ_c, por velocidad.
(b) τ_th (primer cruce e integral) y τ_c frente a ε ∝ v².
(c) τ_th/τ_c: el exponente residual b′.
Fuentes: bounce.dat de ondas_N79_profunda_*, ajuste_tau_th_7v_int.log, τ_c de
auxiliar_p1_malla_b_prima.duraciones_c (las mismas que el v0 y la auditoría).
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from comun_b import (estilo, rotulo, rampa, guardar, COL2, ALT, ACT, ROOT, AZUL, BERM, TINTA)

os.chdir(ROOT)                                   # los auxiliares usan rutas relativas
import auxiliar_p1_malla_b_prima as mg          # noqa: E402
from fig_superficie_borrador import tau_logs, fuerza  # noqa: E402

estilo()
tau = tau_logs()
v = np.array([tau["cruce"][h][0] for h in ALT])
eps = v ** 2
le = np.log(eps)
tc = np.array([mg.duraciones_c(h)[0]["tau_eff"] for h in ALT])
col = rampa(len(ALT))

fig, ax = plt.subplots(1, 3, figsize=(COL2, 2.25))
for c, h, vv, t_c in zip(col, ALT, v, tc):
    t, F = fuerza(h)
    k = int(np.argmax(F))
    ax[0].plot((t - t[k]) / t_c, F / F[k], color=c, lw=0.9)
ax[0].set_xlim(-1.6, 2.4)
ax[0].set_ylim(-0.08, 1.08)
ax[0].set_xlabel(r"$(t-t_{\rm pico})/\tau_c$")
ax[0].set_ylabel(r"$F/F_{\max}$")
ax[0].text(0.97, 0.95, rf"$v={v[0]:.2f}$", transform=ax[0].transAxes, ha="right", va="top",
           fontsize=7, color=col[0])
ax[0].text(0.97, 0.85, rf"$v={v[-1]:.2f}$", transform=ax[0].transAxes, ha="right", va="top",
           fontsize=7, color=col[-1])
rotulo(ax[0], "(a)")

x = np.linspace(eps.min() * 0.85, eps.max() * 1.15, 50)
est = {"cruce": (AZUL, "o", "primer cruce"), "integral": (BERM, "s", "integral")}
for e, (c, mk, nom) in est.items():
    y = np.array([tau[e][h][1] for h in ALT])
    s = np.array([tau[e][h][2] for h in ALT])
    r = mg.wls(le, np.log(y), s / y)
    m, b0 = np.polyfit(le, np.log(y), 1, w=y / s)
    ax[1].errorbar(eps, y, s, fmt=mk, color=c, mfc="white", capsize=1.5, ms=3.5, lw=0.8,
                   label=rf"$\tau_{{\rm th}}$ {nom}: $b={r['bp']:.2f}$")
    ax[1].plot(x, np.exp(b0) * x ** m, color=c, lw=0.7)
    rr = mg.wls(le, np.log(y / tc), s / y)
    m2, b2 = np.polyfit(le, np.log(y / tc), 1, w=y / s)
    ax[2].errorbar(eps, y / tc, s / tc, fmt=mk, color=c, mfc="white", capsize=1.5, ms=3.5, lw=0.8,
                   label=rf"{nom}: $b'={rr['bp']:+.2f}\pm{rr['sB']:.2f}$")
    ax[2].plot(x, np.exp(b2) * x ** m2, color=c, lw=0.7)
rc = mg.wls(le, np.log(tc), np.full(len(tc), 1e-3))
mc, bc = np.polyfit(le, np.log(tc), 1)
ax[1].plot(eps, tc, "^", color=TINTA, ms=3.5, label=rf"$\tau_c$ contacto: $b_c={rc['bp']:.2f}$")
ax[1].plot(x, np.exp(bc) * x ** mc, color=TINTA, lw=0.7)
for a in ax[1:]:
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel(r"$\varepsilon\propto v^2$ [$\sigma^2/\tau^2$]")
    a.set_xticks([0.5, 1, 2, 5])
    a.set_xticklabels(["0.5", "1", "2", "5"])
    a.xaxis.set_minor_formatter(plt.NullFormatter())
ax[1].set_ylabel(r"tiempo [$\tau$]")
ax[1].set_ylim(0.9, 9)
ax[1].set_yticks([1, 2, 5])
ax[1].set_yticklabels(["1", "2", "5"])
ax[1].yaxis.set_minor_formatter(plt.NullFormatter())
ax[1].legend(loc="upper right", fontsize=6, handlelength=1.2)
ax[2].set_ylabel(r"$\tau_{\rm th}/\tau_c$")
ax[2].set_ylim(0.3, 2.2)
ax[2].set_yticks([0.5, 1, 2])
ax[2].set_yticklabels(["0.5", "1", "2"])
ax[2].yaxis.set_minor_formatter(plt.NullFormatter())
ax[2].legend(loc="lower left", fontsize=6, handlelength=1.2)
rotulo(ax[1], "(b)", x=0.05)
rotulo(ax[2], "(c)", x=0.05)
fig.tight_layout(w_pad=0.8)
guardar(fig, "figB2_contacto")
