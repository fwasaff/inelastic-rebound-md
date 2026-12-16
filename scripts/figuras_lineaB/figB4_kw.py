"""figB4_kw.py — Mapas k–ω de P_z en la capa superior (K1, D-018), con las ramas teóricas.

Filas: v mínima (h10) y máxima (h140); columnas: [100] y [110]. Se recalcula el espectro con las
funciones de scripts/analizar_kw_superficie.py (mismo estimador declarado) a partir de la caché
kw_capas.npz de cada corrida. Ramas: c_R del continuo (D-010), Rayleigh de la red (dinámica de red
armónica, dispersion_red_superficie_001.log), c_T, c_L y, en [110], la SH.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from comun_b import (estilo, rotulo, guardar, leer_red, COL2, ACT, AZUL, BERM, VERDE, TINTA,
                     TINTA2, CR, CT, CL, CSH)
import analizar_kw_superficie as kw

estilo()
ck, _ = leer_red()
cmap = LinearSegmentedColormap.from_list("gris", ["#ffffff", "#bdbdbd", "#525252", "#000000"])
fig, axs = plt.subplots(2, 2, figsize=(COL2, 4.3), sharex=True, sharey=True)
for fila, (run, vtxt) in enumerate((("h10", "0.55"), ("h140", "2.66"))):
    d = np.load(ACT / f"ondas_N79_profunda_{run}_zfull/kw_capas.npz")
    m = d["capa"] == 0
    xy, v = d["xy"][m], d["v"][:, m]
    for col, dirc in enumerate(("100", "110")):
        ax = axs[fila, col]
        kmod, V = kw.transformada(xy, v, dirc)
        wp, P, *_ = kw.espectro(V)
        Pz = P[..., 2]
        L = np.log10(Pz / Pz.max() + 1e-9)
        ax.pcolormesh(kmod, wp, L.T, cmap=cmap, vmin=-3.5, vmax=0, shading="nearest",
                      rasterized=True)
        ks, wc, _, _ = kw.cresta(kmod, wp, Pz, kmax=0.6)
        kk = np.linspace(0, 0.85, 20)
        ax.plot(kk, CL[dirc] * kk, color=TINTA2, lw=0.8, ls=":")
        ax.plot(kk, CT[dirc] * kk, color=TINTA2, lw=0.8, ls="--")
        ax.plot(kk, CR[dirc] * kk, color=AZUL, lw=0.9)
        kr = np.array([0] + [a[0] for a in ck[dirc]])
        wr = kr * np.array([ck[dirc][0][1]] + [a[1] for a in ck[dirc]])
        ax.plot(kr, wr, color=BERM, lw=0.9, ls="-.")
        if dirc == "110":
            ax.plot(kk, CSH * kk, color=TINTA2, lw=0.7, ls=(0, (1, 2)))
        ax.plot(ks, wc, "o", ms=2.6, mfc="none", mec=VERDE, mew=0.8)
        ax.set_xlim(0, 0.82)
        ax.set_ylim(0, 6.5)
        rotulo(ax, f"({'ab'[col] if fila == 0 else 'cd'[col]}) [{dirc}], $v={vtxt}$")
        if fila == 1:
            ax.set_xlabel(r"$|k|$ [$\sigma^{-1}$]")
        if col == 0:
            ax.set_ylabel(r"$\omega$ [$\tau^{-1}$]")
        if fila == 0:
            for c, s in ((CL[dirc], "$c_L$"), (CT[dirc], "$c_T$")):
                kx = min(0.78, 6.2 / c)
                ax.text(kx, c * kx, s, fontsize=7, color=TINTA2, ha="right", va="bottom")
            ax.text(0.80, CR[dirc] * 0.80 - 0.15, "$c_R$", fontsize=7, color=AZUL, ha="right",
                    va="top")
            if dirc == "110":
                ax.text(0.80, CSH * 0.80 - 0.1, "SH", fontsize=7, color=TINTA2, ha="right", va="top")
axs[0, 0].plot([], [], color=AZUL, lw=0.9, label="Rayleigh, continuo")
axs[0, 0].plot([], [], color=BERM, lw=0.9, ls="-.", label="Rayleigh, red")
axs[0, 0].plot([], [], "o", ms=2.6, mfc="none", mec=VERDE, label="cresta (MD)")
axs[0, 0].legend(loc="center left", bbox_to_anchor=(0.0, 0.62), fontsize=6.5, handlelength=1.6)
for ax in axs.flat:
    ax.minorticks_off()
fig.tight_layout(h_pad=0.4, w_pad=0.6)
guardar(fig, "figB4_kw")
