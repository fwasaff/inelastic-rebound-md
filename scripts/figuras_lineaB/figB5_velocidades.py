"""figB5_velocidades.py — Velocidades: cresta de K1, frente de energía y dinámica de red.

(a) c de la cresta por corrida en [100] y [110] (K1; con k ≤ 0.6 donde falla K1c, como fija la
    declaración), la cresta [100] con la ventana t < t_imp + 10 (exploratorio) y la velocidad del
    frente de energía (u = 0.15, auditoría p2 §6.1). Referencias: c_R del continuo y de la red.
(b) c(k) = ω/k de la onda superficial en la dinámica de red armónica.
(c) Barrido angular a k = 0.4: la onda superficial es más lenta en [100].
"""
import numpy as np
import matplotlib.pyplot as plt
from comun_b import (estilo, rotulo, guardar, leer_k1, leer_red, leer_cresta_temprana, COL2, CORR,
                     AZUL, BERM, VERDE, TINTA2, CR, CR_RED, CSH, FRENTE_U015)

estilo()
k1, _ = leer_k1()
ck, ang = leer_red()
temp = leer_cresta_temprana()

fig, ax = plt.subplots(1, 3, figsize=(COL2, 2.35), gridspec_kw=dict(width_ratios=[1.35, 1, 1]))
a = ax[0]
v = np.array([k1["100"][r]["v"] for r in CORR])
for d, (c, mk) in (("100", (AZUL, "o")), ("110", (BERM, "s"))):
    y = np.array([k1[d][r]["c"] for r in CORR])
    s = np.array([k1[d][r]["s"] for r in CORR])
    a.errorbar(v, y, s, fmt=mk, color=c, ms=3.5, lw=0.8, capsize=1.5, label=f"cresta [{d}]")
    a.axhline(CR[d], color=c, lw=0.7)
    a.axhline(CR_RED[d], color=c, lw=0.7, ls="-.")
vt = np.array([k1["100"][r]["v"] for r in temp])
a.plot(vt, [temp[r][0] for r in temp], "o", ms=3.5, mfc="white", mec=AZUL, mew=0.8,
       label=r"[100], $t<t_{\rm imp}+10$")
yf = np.array([FRENTE_U015[r] for r in CORR])
a.plot(v, yf, "^-", color=VERDE, ms=3.8, lw=0.8, label="frente de energía")
a.text(1.42, CR["110"] + 0.02, r"$c_R$[110]", fontsize=6.5, color=BERM, ha="center", va="bottom")
a.text(1.42, CR["100"] + 0.02, r"$c_R$[100]", fontsize=6.5, color=AZUL, ha="center", va="bottom")
a.set_xlim(0.45, 2.75)
a.set_ylim(4.45, 6.8)
a.set_xlabel(r"$v$ [$\sigma/\tau$]")
a.set_ylabel(r"velocidad [$\sigma/\tau$]")
a.legend(loc="upper left", fontsize=6, handlelength=1.4, ncol=2, columnspacing=0.8,
         bbox_to_anchor=(0.08, 1.0))
rotulo(a, "(a)")

a = ax[1]
for d, c, mk in (("100", AZUL, "o"), ("110", BERM, "s")):
    kk = np.array([x[0] for x in ck[d]])
    cc = np.array([x[1] for x in ck[d]])
    a.plot(kk, cc, mk + "-", color=c, ms=3, lw=0.8, label=f"red [{d}]")
    a.axhline(CR[d], color=c, lw=0.7, ls=":")
a.text(0.82, CR["110"] + 0.02, "continuo", fontsize=6.5, color=TINTA2, ha="right", va="bottom")
a.set_xlabel(r"$k$ [$\sigma^{-1}$]")
a.set_ylabel(r"$\omega/k$ [$\sigma/\tau$]")
a.set_xlim(0.05, 0.85)
a.set_ylim(4.95, 6.0)
a.legend(loc="center right", fontsize=6.5)
rotulo(a, "(b)", y=0.16)

a = ax[2]
th = np.array([x[0] for x in ang])
a.plot(th, [x[1] for x in ang], "o-", color=TINTA2, ms=3, lw=0.8, label=r"mayor $u_z$ en superficie")
a.plot(th, [x[3] for x in ang], "v--", color="0.55", ms=3, lw=0.7, mfc="white", label="modo más bajo")
a.axhline(CSH, color="0.75", lw=0.6, ls=":")
a.set_xticks([0, 15, 30, 45])
a.set_xticklabels(["0\n[100]", "15", "30", "45\n[110]"])
a.set_xlabel(r"$\theta$ [$^\circ$], $k=0.4$")
a.set_ylabel(r"$\omega/k$ [$\sigma/\tau$]")
a.set_ylim(4.3, 6.25)
a.legend(loc="upper left", fontsize=6.2, handlelength=1.6, bbox_to_anchor=(0.1, 1.0))
rotulo(a, "(c)")
for x in ax:
    x.minorticks_off()
fig.tight_layout(w_pad=1.2)
guardar(fig, "figB5_velocidades")
