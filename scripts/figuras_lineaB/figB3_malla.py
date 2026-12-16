"""figB3_malla.py — Malla declarada de 60 definiciones para b′ (D-009).

Fuente: data/outputs/activo/p1_escala_fuente/malla_b_prima.npz (7 alturas, celdas con voto).
"""
import numpy as np
import matplotlib.pyplot as plt
from comun_b import estilo, guardar, COL2, ACT, AZUL, BERM, TINTA2

estilo()
d = np.load(ACT / "p1_escala_fuente/malla_b_prima.npz", allow_pickle=True)
sel = (d["sub"] == "7") & d["voto"].astype(bool)
est, u, anc, tc, bp, sB, z = (d[k][sel] for k in ("est", "u", "ancho", "tc", "bp", "sB", "z"))
grupos = [(e, uu, a) for e in ("cruce", "integral") for uu in (0.10, 0.15, 0.20) for a in (10, 15)]
nombres = ["tau_eff", "J/Fmax", "|W|", "rms_F", "tau_spec"]
marcas = dict(zip(nombres, ["o", "s", "^", "D", "v"]))
etiq = {"tau_eff": r"$\tau_{\rm eff}$", "J/Fmax": r"$J/F_{\max}$", "|W|": r"$|W|$",
        "rms_F": r"rms$_F$", "tau_spec": r"$\tau_{\rm spec}$"}
color = {"cruce": AZUL, "integral": BERM}
fig, ax = plt.subplots(figsize=(COL2, 2.0))
for gi, (e, uu, a) in enumerate(grupos):
    for ti, n in enumerate(nombres):
        m = (est == e) & np.isclose(u, uu) & (anc == a) & (tc == n)
        if m.sum() != 1:
            continue
        ax.errorbar(gi + (ti - 2) * 0.14, bp[m][0], sB[m][0], fmt=marcas[n], color=color[e], ms=3,
                    lw=0.7, capsize=1.2, mfc=color[e] if abs(z[m][0]) >= 3 else "white",
                    label=etiq[n] if gi == 0 else None)
ax.axhline(0, color=TINTA2, lw=0.6)
ax.axhline(0.275, color=TINTA2, lw=0.7, ls="--")
ax.text(11.5, 0.283, r"$b=0.275$ (sin descontar la fuente)", ha="right", va="bottom", fontsize=7,
        color=TINTA2)
ax.axvline(5.5, color="0.75", lw=0.6, ls=":")
ax.set_xticks(range(12))
ax.set_xticklabels([f"{uu:.2f}/{a}" for (_, uu, a) in grupos], fontsize=6.5)
ax.set_xlabel(r"umbral $u$ del frente / ancho del anillo [$\sigma$]")
ax.set_ylabel(r"$b'$")
ax.text(-0.4, 0.21, "primer cruce", ha="left", fontsize=7.5, color=AZUL)
ax.text(5.8, 0.21, "integral", ha="left", fontsize=7.5, color=BERM)
ax.set_ylim(-0.3, 0.34)
ax.set_xlim(-0.6, 11.6)
ax.minorticks_off()
ax.legend(ncol=5, loc="lower center", fontsize=6.5, columnspacing=0.8, handletextpad=0.2,
          title=r"definición de $\tau_c$", title_fontsize=6.5)
fig.tight_layout()
guardar(fig, "figB3_malla")
