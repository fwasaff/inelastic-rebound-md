"""
fig5_hunter.py — Radiación de contacto puntual (Hunter 1957, ec. 20) frente a α_surf (D-014, D-017).

(a) R_full = α_surf/(W_H/E0) con el espectro completo y (b) R_low, restringido a
ω ≤ c_L/a = 4.77, para la orientación de referencia y las tres típicas (O11, O20, O09);
R = 1 sería acuerdo. (c) fracción de la densidad espectral ω²|f(ω)|² por encima de ω, a v ≈ 2.0, para las cuatro,
con ω = c_L/a y la frecuencia máxima aproximada de la red (27.2 τ⁻¹).
Misma constante y estimadores que scripts/analizar_fuerza_fina.py y scripts/analizar_D017.py.
"""
import matplotlib.pyplot as plt
import numpy as np

from comun import D17, FINA, HS, ORIENT, TINTA, TINTA2, cargar, estilo, guardar, particion, rotulo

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


def serie(base):
    v, Rf, Rl = [], [], []
    for h in HS:
        p = particion(base(h) / "bounce.dat")
        f = cargar(base(h) / "fuerza_fina.dat")
        w, d = espectro(f[:, 0], f[:, 6])
        Wf = KFAC * np.trapezoid(d, w) / p["E0"]
        Wl = KFAC * np.trapezoid(d[w <= WC], w[w <= WC]) / p["E0"]
        v.append(p["v"]); Rf.append(p["a_surf"] / Wf); Rl.append(p["a_surf"] / Wl)
    return np.array(v), np.array(Rf), np.array(Rl), (w, d / np.trapezoid(d, w), p["v"])


estilo()
series = {"ref.": (serie(lambda h: FINA / f"S24f_h{h}"), TINTA, "o")}
for k, (col, mk, _) in ORIENT.items():
    series[k] = (serie(lambda h, k=k: D17 / f"B{k[1:]}_h{h}"), col, mk)
for k, ((v, Rf, Rl, _), _, _) in series.items():
    print(k, "R_full", Rf.round(2), "R_low", Rl.round(2))

fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.3), gridspec_kw=dict(wspace=0.36))
for k, ((v, Rf, Rl, _), col, mk) in series.items():
    mfc = "none" if k == "ref." else col
    ax[0].semilogy(v, Rf, marker=mk, color=col, mfc=mfc, ms=3.5, lw=0.8, label=k)
    ax[1].plot(v, Rl, marker=mk, color=col, mfc=mfc, ms=3.5, lw=0.8, label=k)
for a in ax[:2]:
    a.axhline(1, color=TINTA2, lw=0.6, ls="--")
    a.set_xlabel(r"$v$ ($\sigma/\tau$)")
    a.set_xlim(0.55, 2.1)
ax[0].set_ylim(0.07, 3)
ax[0].set_yticks([0.1, 0.3, 1, 3]); ax[0].set_yticklabels(["0.1", "0.3", "1", "3"])
ax[0].set_ylabel(r"$R_{\rm full}=\alpha_{\rm surf}/(W_H/E_0)$")
ax[0].legend(loc="lower left", handlelength=1.4)
rotulo(ax[0], "(a) espectro completo")
ax[1].set_ylim(0.8, 2.2)
ax[1].set_ylabel(r"$R_{\rm low}$ ($\omega\leq c_L/a$)")
rotulo(ax[1], r"(b) $\omega\leq c_L/a$")

for k, ((_, _, _, (w, d, vv)), col, _) in series.items():
    acum = np.concatenate([[0], np.cumsum(0.5 * (d[1:] + d[:-1]) * np.diff(w))])
    sobre = 1 - acum / acum[-1]
    ax[2].plot(w, sobre, color=col, lw=0.9, label=k)
    print(k, f"fracción > c_L/a: {np.interp(WC, w, sobre):.2f}; > ω_red: {np.interp(WRED, w, sobre):.2f}")
for x, lab, y in [(WC, r"$c_L/a$", 0.55), (WRED, r"$\omega_{\rm red}$", 0.90)]:
    ax[2].axvline(x, color=TINTA2, lw=0.6, ls="--")
    ax[2].text(x + 1.0, y, lab, fontsize=7, color=TINTA2)
ax[2].set_xlim(0, 50)
ax[2].set_ylim(0, 1.02)
ax[2].set_xlabel(r"$\omega$ ($\tau^{-1}$)")
ax[2].set_ylabel(r"fracción de $\omega^2|f|^2$ sobre $\omega$")
ax[2].legend(loc="center right", handlelength=1.2)
rotulo(ax[2], "(c)", x=0.88)
ax[2].text(0.97, 0.85, ha="right", s= rf"$v\approx{vv:.1f}\,\sigma/\tau$", transform=ax[2].transAxes, fontsize=7, va="top")
guardar(fig, "fig5_hunter")
