"""
auxiliar_p2_figura_sinteticos.py — SCRIPT AUXILIAR de P2 (2026-10-15). Figura de los
tests sintéticos a partir de data/outputs/activo/p2_observables/sinteticos_*.npz.
Uso: python3 scripts/auxiliar_p2_figura_sinteticos.py [--fig docs/auditoria/fig_p2_sinteticos.png]
"""
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default="data/outputs/activo/p2_observables")
ap.add_argument("--fig", default="docs/auditoria/fig_p2_sinteticos.png")
a = ap.parse_args()
S = np.load(f"{a.dir}/sinteticos_estatico.npz")
B = np.load(f"{a.dir}/sinteticos_pulso.npz")
d = S["d_mid"]
fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))

x = ax[0, 0]
ells = [1, 2, 3, 5]
for q, mk in zip(range(3), "osv"):
    m = [np.nanmean(S[f"B1_ell{l}__X1"][:, q]) for l in ells]
    s = [np.nanstd(S[f"B1_ell{l}__X1"][:, q]) for l in ells]
    x.errorbar(ells, m, s, fmt=mk, label=f"ξ₁ anillo {q}")
x.plot(ells, [float(S[f"B1_ell{l}__ref_xi_R2"]) for l in ells], "k-", label="R2 (C_amp esperada)")
x.plot(ells, [np.sqrt(2) * l for l in ells], "k:", label="R1: √2 ℓ")
x.set_xlabel("ℓ [σ]"); x.set_ylabel("ξ₁ [σ]"); x.set_title("B1: campo gaussiano, escala conocida"); x.legend(fontsize=7)

x = ax[0, 1]
fns = [0, 0.1, 0.3, 0.5, 0.7, 0.9]
for clave, lab in (("X1", "ξ₁"), ("XI", "ξ_int"), ("XIm", "ξ_int media restada")):
    x.errorbar(fns, [np.nanmean(S[f"B2_fn{f:g}__{clave}"][:, 0]) for f in fns],
               [np.nanstd(S[f"B2_fn{f:g}__{clave}"][:, 0]) for f in fns], fmt="o-", label=lab)
x.axhline(1.125, color="0.5", ls="--", lw=0.8)
x.set_xlabel("fracción de potencia de ruido f_n (ℓ = 3 fijo)"); x.set_title("B2: misma escala, distinta fracción coherente")
x.legend(fontsize=7)

x = ax[0, 2]
fms = [0.05, 0.2, 0.5]
x.plot([0] + fms, [np.nanmean(S["B3_ruido__XI"][:, 0])] + [np.nanmean(S[f"B4a_fm{f:g}__XI"][:, 0]) for f in fms], "o-", label="ξ_int sin restar (ruido + media)")
x.plot([0] + fms, [np.nanmean(S["B3_ruido__XIm"][:, 0])] + [np.nanmean(S[f"B4a_fm{f:g}__XIm"][:, 0]) for f in fms], "s-", label="ξ_int media restada")
x.plot([0] + fms, [np.nanmean(S["B2_fn0__XI"][:, 0])] + [np.nanmean(S[f"B4b_fm{f:g}__XI"][:, 0]) for f in fms], "^-", label="ℓ=3 + media, sin restar")
x.plot([0] + fms, [np.nanmean(S["B2_fn0__XIm"][:, 0])] + [np.nanmean(S[f"B4b_fm{f:g}__XIm"][:, 0]) for f in fms], "v-", label="ℓ=3 + media, restada")
x.set_xlabel("fracción de KE en la media f_m"); x.set_ylabel("ξ_int [σ]"); x.set_title("B3/B4: efecto de la media (anillo 25)")
x.legend(fontsize=7)

x = ax[1, 0]
for lam, col in ((6, "C0"), (10, "C1"), (17, "C2")):
    x.plot(d, S[f"B5_lam{lam}__C"][0], color=col, label=f"λ = {lam}")
x.axhline(1 / np.e, color="0.5", ls=":"); x.axhline(0, color="0.5", lw=0.6)
x.set_xlabel("d [σ]"); x.set_ylabel("C_amp(d)"); x.set_title("B5: ondas isótropas (J0), media de 40 realizaciones"); x.legend(fontsize=7)

x = ax[1, 1]
Ts = B["Ts"]
for clave, lab, mk in (("B6b_sb0.03_amp_tau1", "B6b σ_b=0.03 primer cruce", "o"),
                       ("B6b_sb0.03_amp_taui", "B6b σ_b=0.03 integral", "s"),
                       ("B6b_sb0.1_amp_tau1", "B6b σ_b=0.1 primer cruce", "^"),
                       ("B6b_sb0.1_amp_taui", "B6b σ_b=0.1 integral", "v"),
                       ("B6_sb0.1_amp_taui", "B6 suave σ_b=0.1 integral", "x")):
    v = np.array(B[clave], float)
    v = np.where((v > 0.05) & (v < 20), v, np.nan)
    x.errorbar(Ts, np.nanmedian(v, axis=1), np.nanstd(v, axis=1), fmt=mk + "-", label=lab)
x.plot(Ts, Ts, "k:", label="τ = T")
x.set_xlabel("duración del pulso T [τ]"); x.set_ylabel("τ_app (Tobit de producción)")
x.set_title("B6: pulso SIN decoherencia → τ_app crece con T"); x.legend(fontsize=7)

x = ax[1, 2]
for T, col in ((1.78, "C3"), (3.58, "C0")):
    E = B[f"B6b_sb0.1_T{T}_ej_E"]; X = B[f"B6b_sb0.1_T{T}_ej_x1"]
    o = np.argsort(E)
    x.plot(E[o], X[o], ".-", color=col, label=f"B6b ξ₁, T = {T}")
x.axhline(1.0957, color="0.5", ls="--", lw=0.8)
x.set_xlabel("edad [τ]"); x.set_ylabel("ξ₁ [σ]"); x.set_title("B6b: una realización (σ_b = 0.1)"); x.legend(fontsize=7)
fig.suptitle("P2 — campos sintéticos con la implementación de producción (auxiliar, 2026-10-15)")
fig.tight_layout(); fig.savefig(a.fig, dpi=130, facecolor="white")
print("figura:", a.fig)
