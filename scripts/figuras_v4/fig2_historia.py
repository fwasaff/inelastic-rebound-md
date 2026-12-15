"""
fig2_historia.py — Historia de un impacto representativo (N=79, v=1.16, losa 24x24x14).

(a) altura del CM sobre el nivel de contacto z0; (b) fuerza directa superficie->cúmulo,
muestreada cada paso (D-014); (c) energía por canal / E0 en función de t, desde antes del
contacto hasta el primer apogeo. Al apogeo los valores son los de la Tabla I.
Datos: recalculo_superficie/S24_h28.15/bounce.dat, fuerza_fina/S24f_h28.15/fuerza_fina.dat.
"""
import matplotlib.pyplot as plt
import numpy as np

from comun import CANAL, FINA, G, S24, TINTA2, cargar, estilo, guardar, particion, rotulo

N = 79
estilo()
p = particion(S24 / "S24_h28.15/bounce.dat")
t, Z, vz, KB, TB, VB, Uc, UF, KB3d, KS, PE = p["d"].T
E0, z0, ia = p["E0"], p["z0"], p["i_apo"]
on = np.where(Uc > 0)[0]
t_c = t[on[0]]                       # primer contacto
m = (t > t_c - 4) & (t <= t[ia] + 2)
tt = t[m] - t_c

f = cargar(FINA / "S24f_h28.15/fuerza_fina.dat")
tf, Fz = f[:, 0] - t_c, f[:, 6]

ch = {
    "a_CM": (KB + N * G * (Z - z0)) / E0,       # KE vertical del CM + gravitatoria
    "a_TB": TB / E0,
    "a_dVB": (VB - VB[0]) / E0,
    "a_surf": ((KS + PE) - (KS[0] + PE[0])) / E0,
}
uc = Uc / E0

fig, ax = plt.subplots(3, 1, figsize=(3.4, 4.3), sharex=True,
                       gridspec_kw=dict(height_ratios=[1, 1, 1.6], hspace=0.08))
ax[0].plot(tt, Z[m] - z0, color="k")
ax[0].set_ylabel(r"$Z_{\rm cm}-z_0$ ($\sigma$)")
ax[0].set_ylim(-1.5, 7)
rotulo(ax[0], "(a)")
ax[0].text(0.97, 0.9, r"$v=1.16\,\sigma/\tau$", transform=ax[0].transAxes, ha="right", va="top")

mf = (tf > -4) & (tf < 14)
ax[1].plot(tf[mf], Fz[mf], color="k", lw=0.6)
ax[1].set_ylabel(r"$F_z$ ($\varepsilon/\sigma$)")
rotulo(ax[1], "(b)")

XR = 14.0                                   # ventana: el contacto dura ~6 tau
dy = {"a_CM": 0.0, "a_TB": -0.035, "a_dVB": 0.035, "a_surf": 0.0}
for k, (c, mk, lab) in CANAL.items():
    y = ch[k][m]
    ax[2].plot(tt, y, color=c, lw=0.7)
    ya = ch[k][ia]                          # valor en el primer apogeo (Tabla I)
    ax[2].plot(XR + 0.6, ya, marker=mk, color=c, ms=4, clip_on=False)
    ax[2].text(XR + 1.4, ya + dy[k], lab, color="k", va="center", fontsize=7)
ax[2].plot(tt, uc[m], color=TINTA2, lw=0.8, ls="--")
k = np.argmax(uc[m])
ax[2].text(tt[k] - 1.0, uc[m][k] + 0.02, r"$U_c/E_0$", color="k", fontsize=7, ha="right")
ax[2].set_ylabel(r"energía$/E_0$")
ax[2].set_xlabel(r"$t-t_c$ ($\tau$)")
ax[2].set_xlim(-2, XR)
ax[2].set_ylim(-0.05, 1.05)
ax[2].text(XR - 0.2, 0.97, "marcadores: primer apogeo\n" + rf"($t-t_c={tt[0] + (t[ia] - t[m][0]):.0f}\,\tau$)",
           ha="right", va="top", fontsize=6.5, color=TINTA2)
rotulo(ax[2], "(c)", y=0.6)
for a in ax:
    a.axvline(0, color=TINTA2, lw=0.5, ls=":")
guardar(fig, "fig2_historia")
