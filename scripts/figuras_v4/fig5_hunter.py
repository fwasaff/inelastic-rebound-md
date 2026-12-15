"""
fig5_hunter.py — Radiación de contacto puntual (Hunter 1957, ec. 20) frente a α_surf (D-014).

(a) R = α_surf/(W_H/E0) con el espectro completo (R_full) y restringido a ω ≤ c_L/a = 4.77
(R_low); R = 1 sería acuerdo. (b) densidad espectral ω²|f(ω)|² normalizada para la velocidad
menor y la mayor, con ω = c_L/a y la frecuencia máxima aproximada de la red (27.2 τ⁻¹).
Misma constante y estimadores que scripts/analizar_fuerza_fina.py.
"""
import matplotlib.pyplot as plt
import numpy as np

from comun import CANAL, FINA, HS, TINTA2, cargar, estilo, guardar, particion, rampa, rotulo

C11, C12, C44, RHO = 97.72, 55.63, 55.63, 1.075
K_ = (C11 + 2 * C12) / 3
MU = (C11 - C12 + 3 * C44) / 5
E_V = 9 * K_ * MU / (3 * K_ + MU)
C0 = np.sqrt(E_V / RHO)
KFAC = 8 * 0.5374 * 1.25 * np.sqrt((1 - 0.0625) / 0.5) / (RHO * C0 ** 3)
WC, WRED = 9.534 / 2.0, 27.2


def espectro(t, F, pad=8):
    dt = t[1] - t[0]
    n = len(F) * pad
    sp = np.fft.rfft(F, n=n) * dt / (2 * np.pi)
    w = 2 * np.pi * np.fft.rfftfreq(n, dt)
    return w, w ** 2 * np.abs(sp) ** 2


estilo()
v, Rf, Rl, S = [], [], [], {}
for h in HS:
    p = particion(FINA / f"S24f_h{h}/bounce.dat")
    f = cargar(FINA / f"S24f_h{h}/fuerza_fina.dat")
    w, d = espectro(f[:, 0], f[:, 6])
    Wf = KFAC * np.trapezoid(d, w) / p["E0"]
    Wl = KFAC * np.trapezoid(d[w <= WC], w[w <= WC]) / p["E0"]
    v.append(p["v"]); Rf.append(p["a_surf"] / Wf); Rl.append(p["a_surf"] / Wl)
    S[h] = (w, d / np.trapezoid(d, w), p["v"])
v = np.array(v)
print("R_full", np.round(Rf, 2), "R_low", np.round(Rl, 2))

fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw=dict(wspace=0.28))
ax[0].semilogy(v, Rl, "s-", color="k", ms=4, lw=0.8)
ax[0].semilogy(v, Rf, "o-", color="k", mfc="none", ms=4, lw=0.8)
ax[0].axhline(1, color=TINTA2, lw=0.6, ls="--")
ax[0].text(v[-1] + 0.05, Rl[-1], r"$R_{\rm low}$ ($\omega\leq c_L/a$)", fontsize=7, va="center")
ax[0].text(v[-1] + 0.05, Rf[-1], r"$R_{\rm full}$", fontsize=7, va="center")
ax[0].set_xlim(0.6, 2.75)
ax[0].set_ylim(0.07, 3)
ax[0].set_xlabel(r"$v$ ($\sigma/\tau$)")
ax[0].set_ylabel(r"$R=\alpha_{\rm surf}/(W_H/E_0)$")
ax[0].set_yticks([0.1, 0.3, 1, 3]); ax[0].set_yticklabels(["0.1", "0.3", "1", "3"])
rotulo(ax[0], "(a)", y=0.2)

cols = rampa(2, 0.5, 0.95)
for h, c in zip(["11.03", "79.53"], cols):
    w, d, vv = S[h]
    ax[1].semilogy(w, d, color=c, lw=0.9, label=rf"$v={vv:.2f}$")
for x, lab in [(WC, r"$c_L/a$"), (WRED, r"$\omega_{\rm red}$")]:
    ax[1].axvline(x, color=TINTA2, lw=0.6, ls="--")
    ax[1].text(x * 1.04, 2e-1, lab, fontsize=7, color=TINTA2)
ax[1].set_xlim(0, 60)
ax[1].set_ylim(1e-5, 1)
ax[1].set_xlabel(r"$\omega$ ($\tau^{-1}$)")
ax[1].set_ylabel(r"$\omega^2|f(\omega)|^2$ (normalizada)")
ax[1].legend(loc="lower left")
rotulo(ax[1], "(b)", x=0.85)
guardar(fig, "fig5_hunter")
