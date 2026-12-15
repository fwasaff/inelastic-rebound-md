"""
fig8_estructura.py — Estructura del cúmulo N=79 tras el impacto (D-015, parte B).

(a) S(t): fracción de los 336 enlaces iniciales (r < 1.35 σ) que sobrevive, para las 6
velocidades, desde el primer contacto. (b) T_eff^max = max 2T_B/(3N-3) (toda la corrida, como
B.4) y S medio en función de v; umbrales del criterio declarado (0.30 y 0.88) y la temperatura
de fusión de cúmulos LJ de 147 átomos (0.33, Awasthi 2007).
Datos: sweepN_S24/D79_h*/{traj.lammpstrj,bounce.dat}.
"""
import matplotlib.pyplot as plt
import numpy as np

from comun import HS, SWN, TINTA2, cargar, estilo, guardar, rampa, rotulo

R_ENLACE, DT = 1.35, 0.005


def leer(path):
    ts, X = [], []
    with open(path) as f:
        while f.readline():
            ts.append(int(f.readline())); f.readline(); n = int(f.readline())
            for _ in range(5):
                f.readline()
            a = np.array([f.readline().split() for _ in range(n)], dtype=float)
            X.append(a[np.argsort(a[:, 0])][:, 2:5])
    return np.array(ts) * DT, np.array(X)


estilo()
iu = np.triu_indices(79, 1)
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw=dict(wspace=0.28))
vs, Tm, Sm = [], [], []
for h, c in zip(HS, rampa(len(HS))):
    D = SWN / f"D79_h{h}"
    t, X = leer(D / "traj.lammpstrj")
    d = cargar(D / "bounce.dat")
    tb, Z, TB, Uc = d[:, 0], d[:, 1], d[:, 4], d[:, 6]
    on = np.where(np.abs(Uc) > 1e-9)[0]
    tc = tb[on[0]]
    gaps = np.where(np.diff(on) > 1)[0]
    fin1 = tb[on[gaps[np.argmax(np.diff(tb[on])[gaps] >= 1.0)]]] if len(gaps) else tb[on[-1]]
    nxt = tb[on[gaps + 1]]
    c2 = nxt[nxt - fin1 >= 1.0][0] if np.any(nxt - fin1 >= 1.0) else np.inf
    D0 = np.linalg.norm(X[0][:, None] - X[0][None], axis=2)[iu]
    enl = D0 < R_ENLACE
    S = np.array([np.mean(np.linalg.norm(x[:, None] - x[None], axis=2)[iu][enl] < R_ENLACE) for x in X])
    m = (t > tc - 2) & (t < tc + 40)
    w = (t > fin1 + 2) & (t < c2)
    vs.append(h); Tm.append((2 * TB / 234).max()); Sm.append(S[w].mean())
    ax[0].plot(t[m] - tc, S[m], color=c, lw=0.8, label=h)
ax[0].set_xlabel(r"$t-t_c$ ($\tau$)")
ax[0].set_ylabel(r"$S$ (enlaces iniciales)")
ax[0].set_ylim(0.7, 1.01)
rotulo(ax[0], "(a)", x=0.9, y=0.12)

# velocidades de impacto: las de la Tabla I (mismas corridas que S24, C7 bit a bit)
V = np.array([0.669, 0.922, 1.157, 1.427, 1.711, 2.006])
h_ = ax[0].get_legend_handles_labels()[0]
ax[0].legend(h_, [f"{x:.2f}" for x in V], title=r"$v$ ($\sigma/\tau$)", title_fontsize=7,
             loc="lower right", ncol=2, bbox_to_anchor=(1.0, 0.18))
ok = (np.array(Tm) < 0.30) & (np.array(Sm) >= 0.88)
ax[1].plot(V[ok], np.array(Tm)[ok], "o", color="k", ms=4, label="sólida")
ax[1].plot(V[~ok], np.array(Tm)[~ok], "o", color="k", mfc="none", ms=4, label="no sólida")
ax[1].axhline(0.30, color=TINTA2, lw=0.6, ls="--")
ax[1].axhline(0.33, color=TINTA2, lw=0.6, ls=":")
ax[1].text(0.66, 0.305, "umbral declarado 0.30", fontsize=6.5, color=TINTA2, va="bottom")
ax[1].text(0.66, 0.335, r"fusión LJ$_{147}$ (0.33)", fontsize=6.5, color=TINTA2, va="bottom")
ax[1].set_xlabel(r"$v$ ($\sigma/\tau$)")
ax[1].set_ylabel(r"$T_{\rm eff}^{\max}$ ($\varepsilon/k_B$)")
ax[1].set_ylim(0, 0.45); ax[1].set_xlim(0.6, 2.2)
ax[1].legend(loc="lower right")
rotulo(ax[1], "(b)")
for x, y, s in zip(V, Tm, Sm):
    ax[1].text(x + 0.04, y - 0.012, f"{s:.3f}", fontsize=6, ha="left", color=TINTA2)
ax[1].text(0.97, 0.3, r"rótulos: $S$ medio", transform=ax[1].transAxes, ha="right", fontsize=6.5, color=TINTA2)
print("Tmax", np.round(Tm, 3), "Smedio", np.round(Sm, 3))
guardar(fig, "fig8_estructura")
