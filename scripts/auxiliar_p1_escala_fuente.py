"""
auxiliar_p1_escala_fuente.py — SCRIPT AUXILIAR de la etapa P1 (2026-10-15).
No forma parte de la cadena de análisis del proyecto. Implementa la declaración
previa D-003 (docs/protocolo/decisions.md); informe en
docs/auditoria/2026-10-15_p1_escala_fuente.md.

Solo lee datos existentes:
  - bounce.dat de las 7 corridas ondas_N79_profunda_h*_zfull (Vcmz, Uc)
  - data/outputs/activo/ajuste_tau_th_7v_int.log      (τ_th y σ, bootstrap por puntos)
  - data/outputs/activo/ajuste_tau_th_7v_bloques.log  (σ, bootstrap por bloques L=8)
  - fig_coherencia_Cd.npz de cada corrida (curvas ξ(edad), vía ajustar_tau_th_7v_int)
  - opcional: data/outputs/activo/p1_escala_fuente/fuerza_directa_h*.npz
    (de scripts/auxiliar_p1_fuerza_directa.py)

Fuerza de contacto reconstruida (balance de momento de la bola, ver el informe §2):
    M dV_cm,z/dt = F_c,z − M g      ⇒      F_rec = M·dVcmz/dt + M·g
M = 79 (masa 1 por átomo), g = 0.026. dVcmz/dt por diferencias centradas.

Escribe un resumen en stdout y la figura en --fig.

Uso:
  python3 scripts/auxiliar_p1_escala_fuente.py \
      --fig docs/auditoria/fig_p1_escala_fuente.png
"""
import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))

ALTURAS = ["10", "17", "28.15", "56.93", "79.03", "109", "140"]
SOLIDO = {"10", "17", "28.15", "56.93"}
BASE = "data/outputs/activo/ondas_N79_profunda_h{h}_zfull"
M, G = 79.0, 0.026

ap = argparse.ArgumentParser()
ap.add_argument("--fig", default="docs/auditoria/fig_p1_escala_fuente.png")
ap.add_argument("--dirf", default="data/outputs/activo/p1_escala_fuente")
a = ap.parse_args()


# ---------------------------------------------------------------- fuerza y duraciones
def fuerza(h):
    d = np.loadtxt(f"{BASE.format(h=h)}/bounce.dat", comments="#")
    t, z, vz, uc = d[:, 0], d[:, 1], d[:, 2], d[:, 6]
    F = M * np.gradient(vz, t) + M * G
    t_imp = t[np.argmin(z)]
    v = float(np.max(np.abs(vz[t <= t_imp])))
    return t, F, uc, t_imp, v


def ventana(t, F, frac=None, ancho=None):
    k = int(np.argmax(F))
    if ancho is not None:
        return (t >= t[k] - ancho) & (t <= t[k] + ancho)
    u = frac * F[k]
    i = k
    while i > 0 and F[i - 1] > u:
        i -= 1
    j = k
    while j < len(F) - 1 and F[j + 1] > u:
        j += 1
    w = np.zeros(len(F), bool); w[i:j + 1] = True
    return w


def duraciones(t, F, w):
    dt = t[1] - t[0]
    f = F[w]
    J = f.sum() * dt
    Jneg = -f[f < 0].sum() * dt
    teff = J ** 2 / (np.sum(f ** 2) * dt)
    k = int(np.argmax(F)); half = F[k] / 2
    # FWHM interpolada
    i = k
    while i > 0 and F[i] > half:
        i -= 1
    j = k
    while j < len(F) - 1 and F[j] > half:
        j += 1
    tl = t[i] + (half - F[i]) * (t[i + 1] - t[i]) / (F[i + 1] - F[i])
    tr = t[j - 1] + (F[j - 1] - half) * (t[j] - t[j - 1]) / (F[j - 1] - F[j])
    return dict(teff=teff, fwhm=tr - tl, JF=J / F[k], largo=t[w][-1] - t[w][0] + dt,
                J=J, Jneg_frac=Jneg / max(J + Jneg, 1e-30), fmin_rel=f.min() / F[k],
                Fmax=F[k], t_pico=t[k])


# ---------------------------------------------------------------- τ_th de los logs
def leer_tau_int():
    txt = open("data/outputs/activo/ajuste_tau_th_7v_int.log").read()
    secc = {"cruce": "### PRIMER CRUCE", "integral": "### INTEGRAL, piso = mediana"}
    out = {}
    for k, cab in secc.items():
        bloque = txt.split(cab)[1].split("###")[0]
        filas = re.findall(r"^\s*([\d.]+)\s+([\d.]+)\s+\d+\s+\d+\s+[-\d.]+\s+([\d.]+)\s+±\s+([\d.]+)",
                           bloque, re.M)
        out[k] = {f[0]: (float(f[1]), float(f[2]), float(f[3])) for f in filas[:7]}
        assert set(out[k]) == set(ALTURAS), (k, out[k].keys())
    return out


def leer_sigma_bloques(L=8):
    txt = open("data/outputs/activo/ajuste_tau_th_7v_bloques.log").read()
    out = {}
    for k, cab in {"cruce": "### cruce", "integral": "### integral(piso=dato)"}.items():
        bloque = txt.split(cab)[1].split("###")[0]
        fila = re.search(rf"^\s+{L}\s+([\d.\s]+)$", bloque, re.M).group(1).split()
        out[k] = dict(zip(ALTURAS, map(float, fila)))
    return out


def ajuste(x, y, sy=None):
    """y = c + m x, mínimos cuadrados (ponderados si sy). Devuelve m, σ_m, c, χ², gl."""
    w = np.ones_like(y) if sy is None else 1 / sy ** 2
    X = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    m, c = cov @ X.T @ (w * y)
    chi2 = float(np.sum(w * (y - m * x - c) ** 2)); gl = len(x) - 2
    if sy is None:                                   # σ por residuos
        s2 = chi2 / gl
        return m, float(np.sqrt(cov[0, 0] * s2)), c, chi2, gl
    return m, float(np.sqrt(cov[0, 0])), c, chi2, gl


# ================================================================= 1. fuerza
print("=" * 96)
print("P1 — escala temporal de la fuente (declaración D-003)")
print("=" * 96)
R = {}
print("\n[1] Control de caída libre: F_rec antes del primer Uc>0 (debe ser ~0)")
for h in ALTURAS:
    t, F, uc, t_imp, v = fuerza(h)
    pre = (t < t[np.argmax(uc > 0)] - 0.2) & (t > 0.2)
    R[h] = dict(t=t, F=F, uc=uc, t_imp=t_imp, v=v)
    print(f"  h{h:>6}: v={v:.3f}  max|F_rec| en caída libre = {np.max(np.abs(F[pre])):.2e}"
          f"  (M g = {M*G:.3f}; n={pre.sum()})   t_imp={t_imp:.1f}")

print("\n[2] Duraciones (ventana principal: F > 1 % F_max, conexa)")
print(f"  {'h0':>6} {'v':>6} {'F_max':>7} {'τ_eff':>6} {'FWHM':>6} {'J/Fmax':>7} {'|W|':>5}"
      f" {'Fmin/Fmax':>9} {'Jneg':>6} {'t_pico-t_imp':>12}")
for h in ALTURAS:
    r = R[h]
    w = ventana(r["t"], r["F"], frac=0.01)
    du = duraciones(r["t"], r["F"], w)
    r.update(du=du, w=w)
    r["sens"] = {lab: duraciones(r["t"], r["F"], ventana(r["t"], r["F"], **kw))["teff"]
                 for lab, kw in [("0.1%", dict(frac=0.001)), ("1%", dict(frac=0.01)),
                                 ("5%", dict(frac=0.05)), ("±6τ", dict(ancho=6.0))]}
    # τ_eff de Uc (la de la auditoría), para comparar
    u = np.clip(r["uc"], 0, None); dt = r["t"][1] - r["t"][0]
    r["teff_uc"] = (u.sum() * dt) ** 2 / (np.sum(u ** 2) * dt)
    print(f"  {h:>6} {r['v']:6.3f} {du['Fmax']:7.2f} {du['teff']:6.3f} {du['fwhm']:6.3f}"
          f" {du['JF']:7.3f} {du['largo']:5.2f} {du['fmin_rel']:9.4f} {du['Jneg_frac']:6.4f}"
          f" {du['t_pico']-r['t_imp']:12.2f}")
print("\n  Sensibilidad de τ_eff a la ventana:")
print(f"  {'h0':>6} " + " ".join(f"{k:>7}" for k in ["0.1%", "1%", "5%", "±6τ"]) + f" {'τ_eff(Uc)':>9}")
for h in ALTURAS:
    print(f"  {h:>6} " + " ".join(f"{R[h]['sens'][k]:7.3f}" for k in ["0.1%", "1%", "5%", "±6τ"])
          + f" {R[h]['teff_uc']:9.3f}")

# ================================================================= 2. fuerza directa
print("\n[3] Validación contra la fuerza directa del dump (auxiliar_p1_fuerza_directa.py)")
hay_dir = False
for h in ALTURAS:
    p = f"{a.dirf}/fuerza_directa_h{h}.npz"
    if not os.path.exists(p):
        print(f"  h{h:>6}: sin {p}")
        continue
    hay_dir = True
    q = np.load(p)
    td = q["t_rel"] + R[h]["t_imp"]
    Fi = np.interp(td, R[h]["t"], R[h]["F"])
    Fm = R[h]["du"]["Fmax"]
    # Uc directo vs bounce.dat en instantes comunes (multiplos de 0.5 τ)
    comunes = [k for k, tt in enumerate(td) if np.min(np.abs(R[h]["t"] - tt)) < 1e-6]
    du_rel = [abs(q["Uc_dir"][k] - R[h]["uc"][np.argmin(np.abs(R[h]["t"] - td[k]))])
              / max(R[h]["uc"].max(), 1e-12) for k in comunes]
    # τ_eff con F_dir muestreada a 0.25 τ vs F_rec submuestreada igual
    dt25 = 0.25
    fd = np.clip(q["Fz_dir"], 0, None)
    te_dir = (fd.sum() * dt25) ** 2 / (np.sum(fd ** 2) * dt25)
    fr = np.clip(Fi, 0, None)
    te_rec25 = (fr.sum() * dt25) ** 2 / (np.sum(fr ** 2) * dt25)
    R[h]["dir"] = dict(td=td, Fd=q["Fz_dir"], te_dir=te_dir, te_rec25=te_rec25)
    print(f"  h{h:>6}: frames={len(td)} [{q['t_rel'].min():.2f},{q['t_rel'].max():.2f}]  "
          f"max|F_rec−F_dir|/F_max = {np.max(np.abs(Fi - q['Fz_dir']))/Fm:.3f}  "
          f"max|ΔUc|/Uc_max = {max(du_rel) if du_rel else np.nan:.1e}  "
          f"τ_eff(F_dir,0.25τ) = {te_dir:.3f}  τ_eff(F_rec,0.25τ) = {te_rec25:.3f}  "
          f"impulso fuera de la ventana dump: F_dir(extremos)/F_max = "
          f"{q['Fz_dir'][0]/Fm:.3f}, {q['Fz_dir'][-1]/Fm:.3f}")

# ================================================================= 3. exponentes
TAU = leer_tau_int()
S8 = leer_sigma_bloques(8)
v = np.array([R[h]["v"] for h in ALTURAS])
le = np.log(v ** 2)
print("\n[4] τ_th leídos de los logs (sin recalcular):")
for est in ("cruce", "integral"):
    print(f"  {est:>8}: " + "  ".join(f"h{h}={TAU[est][h][1]:.2f}±{TAU[est][h][2]:.2f}(L8 {S8[est][h]:.2f})"
                                       for h in ALTURAS))
    vv = np.array([TAU[est][h][0] for h in ALTURAS])
    assert np.allclose(vv, v, atol=6e-4), "v del log != v de bounce.dat"

defs = {"τ_eff(F) [principal]": lambda h: R[h]["du"]["teff"],
        "FWHM(F)": lambda h: R[h]["du"]["fwhm"],
        "J/F_max": lambda h: R[h]["du"]["JF"],
        "|W| (1 %)": lambda h: R[h]["du"]["largo"],
        "τ_eff(F), W 0.1 %": lambda h: R[h]["sens"]["0.1%"],
        "τ_eff(F), W 5 %": lambda h: R[h]["sens"]["5%"],
        "τ_eff(F), ±6τ": lambda h: R[h]["sens"]["±6τ"],
        "τ_eff(Uc) [auditoría]": lambda h: R[h]["teff_uc"]}
if hay_dir and all("dir" in R[h] for h in ALTURAS):
    defs["τ_eff(F_dir, dump 0.25τ)"] = lambda h: R[h]["dir"]["te_dir"]

print("\n[5] Exponente de cada τ_c en ε  (ln τ_c = c − b_c ln ε; σ por residuos, sin pesos)")
for nom, fn in defs.items():
    tc = np.array([fn(h) for h in ALTURAS])
    m, sm, c, chi2, gl = ajuste(le, np.log(tc))
    ms, sms, *_ = ajuste(le[:4], np.log(tc[:4]))
    print(f"  {nom:<26} b_c = {-m:+.3f} ± {sm:.3f}   [sólido(4): {-ms:+.3f} ± {sms:.3f}]   "
          f"τ_c = " + " ".join(f"{x:.2f}" for x in tc))

print("\n[6] b (τ_th solo) y b′ (τ_th/τ_c), ajuste ponderado por (σ_τ/τ)²; IC95 = ±1.96σ")
filas_b = []
for est in ("cruce", "integral"):
    tau = np.array([TAU[est][h][1] for h in ALTURAS])
    for slab, sig in (("L=0", np.array([TAU[est][h][2] for h in ALTURAS])),
                      ("L=8", np.array([S8[est][h] for h in ALTURAS]))):
        for sub, idx in (("7", np.arange(7)), ("sólido 4", np.arange(4))):
            sy = sig[idx] / tau[idx]
            m, sm, c, chi2, gl = ajuste(le[idx], np.log(tau[idx]), sy)
            print(f"\n  {est:<8} σ {slab}  {sub:<8}  b  = {-m:+.3f} ± {sm:.3f} ({-m/sm:+.1f}σ) χ²/gl={chi2:.1f}/{gl}")
            for nom, fn in defs.items():
                tc = np.array([fn(h) for h in ALTURAS])[idx]
                mp, smp, cp, chi2p, glp = ajuste(le[idx], np.log(tau[idx] / tc), sy)
                # modelo de un parámetro τ = k τ_c (b′ = 0)
                y0 = np.log(tau[idx] / tc); w0 = 1 / sy ** 2
                k0 = np.sum(w0 * y0) / np.sum(w0); chi0 = float(np.sum(w0 * (y0 - k0) ** 2))
                filas_b.append((est, slab, sub, nom, -mp, smp))
                print(f"     {nom:<26} b′ = {-mp:+.3f} ± {smp:.3f} ({-mp/smp:+.1f}σ)"
                      f"  IC95 [{-mp-1.96*smp:+.2f},{-mp+1.96*smp:+.2f}]  χ²/gl={chi2p:.1f}/{glp}"
                      f"  | b′=0: χ²/gl={chi0:.1f}/{len(idx)-1}")

# ================================================================= 4. residuos y colapso
print("\n[7] ¿Co-varían más allá de la ley de potencias? corr. de residuos ln τ_th vs ln τ_c")
tc0 = np.array([R[h]["du"]["teff"] for h in ALTURAS])
for est in ("cruce", "integral"):
    tau = np.array([TAU[est][h][1] for h in ALTURAS])
    m1, _, c1, *_ = ajuste(le, np.log(tau)); m2, _, c2, *_ = ajuste(le, np.log(tc0))
    r1 = np.log(tau) - (m1 * le + c1); r2 = np.log(tc0) - (m2 * le + c2)
    print(f"  {est:<8} r = {np.corrcoef(r1, r2)[0,1]:+.2f}   residuos τ_th: "
          + " ".join(f"{x:+.2f}" for x in r1) + "   τ_c: " + " ".join(f"{x:+.2f}" for x in r2))
    cv = lambda x: np.std(x, ddof=1) / np.mean(x)
    print(f"           CV(τ_th) = {cv(tau):.3f}   CV(τ_th/τ_c) = {cv(tau/tc0):.3f}   "
          f"τ_th/τ_c = " + " ".join(f"{x:.2f}" for x in tau / tc0))

# forma del pulso: autosemejanza F/F_max vs (t − t_pico)/τ_c
print("\n[8] Autosemejanza de la fuente: rms[F/Fmax(s) − ref(s)], s=(t−t_pico)/τ_eff, s∈[−2,2]")
s = np.linspace(-2, 2, 161)
ref = None
formas = {}
for h in ALTURAS:
    r = R[h]
    sh = (r["t"] - r["du"]["t_pico"]) / r["du"]["teff"]
    formas[h] = np.interp(s, sh, r["F"] / r["du"]["Fmax"])
ref = formas["28.15"]
print("  " + "  ".join(f"h{h}: {np.sqrt(np.mean((formas[h]-ref)**2)):.3f}" for h in ALTURAS))
print("  (asimetría) fracción del impulso antes del pico: " + "  ".join(
    f"h{h}: {R[h]['F'][R[h]['w'] & (R[h]['t'] <= R[h]['du']['t_pico'])].sum() / R[h]['F'][R[h]['w']].sum():.2f}"
    for h in ALTURAS))

# ================================================================= 4b. escalón (EXPLORATORIO)
# Añadido tras ver la figura (post hoc, NO declarado en D-003): ξ parece quedarse
# alto y caer de golpe cerca de edad ≈ τ_c. Se ajusta un escalón ξ = hi (edad < t*),
# lo (edad ≥ t*) por mínimos cuadrados y se compara la dispersión de t* y de t*/τ_c.
from ajustar_tau_th_7v_int import cargar_int


def escalon(e, x):
    o = np.argsort(e); e, x = e[o], x[o]
    best = (np.inf, np.nan)
    for k in range(3, len(e) - 2):
        sse = np.sum((x[:k] - x[:k].mean()) ** 2) + np.sum((x[k:] - x[k:].mean()) ** 2)
        if sse < best[0]:
            best = (sse, 0.5 * (e[k - 1] + e[k]))
    return best[1]


print("\n[9] EXPLORATORIO (post hoc): escalón t* en ξ(edad); CV de t* frente a t*/τ_c")
for est in ("cruce", "integral"):
    ts = np.array([escalon(*cargar_int(h, 6.0, est)[:2]) for h in ALTURAS])
    cv = lambda x: np.std(x, ddof=1) / np.mean(x)
    print(f"  {est:<8} t* = " + " ".join(f"{x:.2f}" for x in ts)
          + f"   t*/τ_c = " + " ".join(f"{x:.2f}" for x in ts / tc0)
          + f"   CV(t*) = {cv(ts):.3f}   CV(t*/τ_c) = {cv(ts / tc0):.3f}")

# ================================================================= 5. figura
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ajustar_tau_th_7v_int import cargar_int

col = {h: plt.cm.viridis(i / 6) for i, h in enumerate(ALTURAS)}
fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
for h in ALTURAS:
    r = R[h]
    tt = r["t"] - r["du"]["t_pico"]
    ax[0, 0].plot(tt, r["F"], color=col[h], lw=1.2, label=f"h{h} v={r['v']:.2f}")
    if "dir" in r:
        ax[0, 0].plot(r["dir"]["td"] - r["du"]["t_pico"], r["dir"]["Fd"], "o", ms=2.5, color=col[h])
    ax[0, 1].plot(s, formas[h], color=col[h], lw=1.2)
ax[0, 0].set_xlim(-5, 5); ax[0, 0].set_xlabel(r"$t-t_{\rm pico}$ [$\tau$]")
ax[0, 0].set_ylabel(r"$F_{c,z}$ [$\epsilon/\sigma$]")
ax[0, 0].set_title("F_rec = M dVz/dt + Mg (líneas); F directa del dump (puntos)")
ax[0, 0].legend(fontsize=7)
ax[0, 1].set_xlabel(r"$(t-t_{\rm pico})/\tau_c$"); ax[0, 1].set_ylabel(r"$F/F_{\max}$")
ax[0, 1].set_title(r"Forma de la fuente reescalada ($\tau_c=\tau_{\rm eff}$)")

for est, j in (("cruce", 0), ("integral", 1)):
    tau = np.array([TAU[est][hh][1] for hh in ALTURAS]); st = np.array([TAU[est][hh][2] for hh in ALTURAS])
    ax[0, 2].errorbar(tc0, tau, st, fmt="o" if j == 0 else "s", ms=5, capsize=2,
                      label=f"τ_th {est}")
ax[0, 2].set_xscale("log"); ax[0, 2].set_yscale("log")
ax[0, 2].set_xlabel(r"$\tau_c$ = $\tau_{\rm eff}(F)$ [$\tau$]"); ax[0, 2].set_ylabel(r"$\tau_{th}$ [$\tau$]")
ax[0, 2].set_title("τ_th frente a τ_c (las 7 alturas)"); ax[0, 2].legend(fontsize=8)

for j, est in enumerate(("cruce", "integral")):
    for h in ALTURAS:
        edad, xi, _, _ = cargar_int(h, 6.0, est)
        o = np.argsort(edad)
        ax[1, 0 + j].plot(edad[o] / R[h]["du"]["teff"], xi[o], ".", ms=3, color=col[h])
    ax[1, j].set_xlabel(r"edad $/\tau_c$")
    ax[1, j].set_ylabel(r"$\xi$ [$\sigma$] (" + est + ")")
    ax[1, j].set_title(f"Colapso: ξ ({est}) frente a edad/τ_c — inspección visual")
for h in ALTURAS:
    edad, xi, _, _ = cargar_int(h, 6.0, "cruce")
    o = np.argsort(edad)
    ax[1, 2].plot(edad[o], xi[o], ".", ms=3, color=col[h])
ax[1, 2].set_xlabel(r"edad [$\tau$] (sin reescalar)"); ax[1, 2].set_ylabel(r"$\xi$ primer cruce [$\sigma$]")
ax[1, 2].set_title("Control: ξ (primer cruce) frente a edad sin reescalar")
fig.suptitle("P1 — escala temporal de la fuente (auxiliar_p1_escala_fuente.py; exploratorio salvo D-003)")
fig.tight_layout()
fig.savefig(a.fig, dpi=130, facecolor="white")
print(f"\nFigura: {a.fig}")
