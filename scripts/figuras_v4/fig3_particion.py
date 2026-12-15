"""
fig3_particion.py — Partición de la energía en el primer apogeo en función de v (N=79, 24x24x14).

Canales: α_CM, α_TB, α_ΔVB, α_surf (α_lat < 1e-3, no se dibuja).
(a) Media ± sd sobre el conjunto de orientaciones (D-016, orientaciones_S24/O*_h*; mínimo 10
completas) y la orientación canónica (S24_h*) como marcador abierto. Sin conjunto: solo la
canónica, con las bandas de regímenes I, II, III.
(b) α_TB contra α_surf de cada corrida del conjunto, color por velocidad (rampa de un tono).
"""
import matplotlib.pyplot as plt
import numpy as np

from comun import CANAL, DATA, HS, S24, TINTA2, estilo, guardar, particion, rotulo, separar

estilo()
P = [particion(S24 / f"S24_h{h}/bounce.dat") for h in HS]
v = np.array([p["v"] for p in P])

ORI = DATA / "orientaciones_S24"
ens = {}
if ORI.exists():
    ks = sorted({d.name.split("_")[0] for d in ORI.glob("O*_h*")})
    ks = [k for k in ks if all((ORI / f"{k}_h{h}/DONE").exists() for h in HS)]
    if len(ks) >= 10:
        ens = {h: [particion(ORI / f"{k}_h{h}/bounce.dat") for k in ks] for h in HS}
        print(f"conjunto de orientaciones: {len(ks)} completas")

if ens:
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(3.4, 4.9), gridspec_kw=dict(height_ratios=[1, 0.9], hspace=0.42))
else:
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    for x0, x1, lab in [(0.6, 0.78, "I"), (0.84, 1.55, "II"), (1.6, 2.1, "III")]:
        ax.axvspan(x0, x1, color="0.93" if lab != "II" else "0.88", lw=0, zorder=0)
        ax.text((x0 + x1) / 2, 0.97, lab, ha="center", va="top", fontsize=7, color=TINTA2)
DX = dict(a_CM=-0.024, a_TB=-0.008, a_dVB=0.008, a_surf=0.024)
ylab = {}
for k, (c, mk, lab) in CANAL.items():
    y = np.array([p[k] for p in P])
    if ens:
        ym = np.array([np.mean([q[k] for q in ens[h]]) for h in HS])
        ys = np.array([np.std([q[k] for q in ens[h]], ddof=1) for h in HS])
        vm = np.array([np.mean([q["v"] for q in ens[h]]) for h in HS])
        ax.errorbar(vm + DX[k], ym, ys, color=c, marker=mk, ms=4, lw=1, capsize=2)
        ax.plot(v, y, ls="none", marker=mk, mfc="none", mec=c, ms=4)
        yl = ym[-1]
    else:
        ax.plot(v, y, color=c, marker=mk, ms=4, lw=1)
        yl = y[-1]
    ylab[k] = yl
yy = separar([ylab[k] for k in CANAL], 0.055)
for (k, (c, mk, lab)), y_ in zip(CANAL.items(), yy):
    ax.text(v[-1] + 0.06, y_, lab, va="center", fontsize=7)
ax.set_xlim(0.6, 2.25)
ax.set_ylim(0, 1.0)
ax.set_xlabel(r"$v$ ($\sigma/\tau$)")
ax.set_ylabel(r"fracción de $E_0$")
sec = ax.secondary_xaxis("top", functions=(lambda x: 158 * x, lambda x: x / 158))
sec.set_xlabel(r"$v$ (m/s, argón)", fontsize=7)
sec.tick_params(labelsize=6.5)
if ens:
    rotulo(ax, "(a)", x=0.04, y=0.96)
    from comun import rampa
    cols = rampa(len(HS))
    for h, c in zip(HS, cols):
        bx.plot([q["a_surf"] for q in ens[h]], [q["a_TB"] for q in ens[h]], ls="none",
                marker="o", ms=3.2, mfc=c, mec="white", mew=0.4,
                label=rf"${np.mean([q['v'] for q in ens[h]]):.2f}$")
    bx.plot([p["a_surf"] for p in P], [p["a_TB"] for p in P], ls="none", marker="o", ms=4,
            mfc="none", mec=TINTA2, mew=0.7, label="canónica")
    bx.set_xlabel(r"$\alpha_{\rm surf}$")
    bx.set_ylabel(r"$\alpha_{T_B}$")
    bx.set_xlim(0, 0.5)
    bx.set_ylim(0, 0.5)
    bx.legend(title=r"$v$ ($\sigma/\tau$)", title_fontsize=7, fontsize=6.5, ncol=2,
              loc="upper right", handletextpad=0.2, columnspacing=0.6)
    rotulo(bx, "(b)", x=0.04, y=0.96)
guardar(fig, "fig3_particion")
