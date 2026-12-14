"""
auxiliar_p1_malla_b_prima.py — SCRIPT AUXILIAR de P1 (2026-10-29), objeción 17.
No forma parte de la cadena de análisis del proyecto. Declaración previa:
docs/protocolo/2026-10-29_p1_malla_declaracion_previa.md (criterio fijado ANTES de correr).

Malla de definiciones para b′ en  ln(τ_th/τ_c) = c − b′ ln ε:
  τ_c   : τ_eff, J/F_max, |W|, rms_F, τ_spec          (5; FWHM aparte, sin voto)
  τ_th  : {cruce, integral} × u ∈ {0.10, 0.15, 0.20} × ancho ∈ {10, 15}   (12 conjuntos)
Reutiliza las funciones de auxiliar_p2_analisis_real.py (misma edad, mismos frames).

Uso:  python3 scripts/auxiliar_p1_malla_b_prima.py [--nboot 200]
"""
import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import auxiliar_p2_analisis_real as p2
from ajustar_tau_th_robusto import R_SAT_TOL, v_impacto

ALT, SOL, BASE, DIR, M, G = p2.ALTURAS, p2.SOLIDO, p2.BASE, p2.DIR, p2.M_BOLA, p2.G
CONTROL = ("cruce", 0.15, 10, "tau_eff")
B_CONTROL_LOG = "data/outputs/activo/p2_observables/analisis_real.log"


# ------------------------------------------------------------------ τ_c
def duraciones_c(h):
    d = np.loadtxt(f"{BASE.format(h=h)}/bounce.dat", comments="#")
    t, vz, uc = d[:, 0], d[:, 2], d[:, 6]
    F = M * np.gradient(vz, t) + M * G
    dt = t[1] - t[0]
    k = int(np.argmax(F)); u = 0.01 * F[k]
    i = k
    while i > 0 and F[i - 1] > u:
        i -= 1
    j = k
    while j < len(F) - 1 and F[j + 1] > u:
        j += 1
    tt, f = t[i:j + 1], F[i:j + 1]
    J = f.sum() * dt
    tbar = np.sum(tt * f) / np.sum(f)
    fd = np.gradient(f, dt)
    out = {"tau_eff": J ** 2 / (np.sum(f ** 2) * dt),
           "J/Fmax": J / F[k],
           "|W|": tt[-1] - tt[0] + dt,
           "rms_F": float(np.sqrt(np.sum((tt - tbar) ** 2 * f) / np.sum(f))),
           "tau_spec": float(np.sqrt(np.sum(f ** 2) / np.sum(fd ** 2)))}
    half = F[k] / 2                                   # FWHM(F), interpolada (sin voto)
    a = k
    while a > 0 and F[a] > half:
        a -= 1
    b = k
    while b < len(F) - 1 and F[b] > half:
        b += 1
    tl = t[a] + (half - F[a]) * (t[a + 1] - t[a]) / (F[a + 1] - F[a])
    tr = t[b - 1] + (F[b - 1] - half) * (t[b] - t[b - 1]) / (F[b - 1] - F[b])
    sin_voto = {"FWHM(F)": tr - tl}
    ku = int(np.argmax(uc)); hu = uc[ku] / 2          # FWHM(Uc), sin interpolar (sin voto)
    a = ku
    while a > 0 and uc[a] > hu:
        a -= 1
    b = ku
    while b < len(uc) - 1 and uc[b] > hu:
        b += 1
    sin_voto["FWHM(Uc)"] = t[b] - t[a]
    return out, sin_voto


# ------------------------------------------------------------------ ajuste
def wls(x, y, sy):
    ok = np.isfinite(y) & np.isfinite(sy) & (sy > 0)
    x, y, sy = x[ok], y[ok], sy[ok]
    if x.size < 3:
        return None
    w = 1 / sy ** 2
    X = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    m, c = cov @ X.T @ (w * y)
    chi2 = float(np.sum(w * (y - m * x - c) ** 2)); gl = x.size - 2
    s = float(np.sqrt(cov[0, 0]))
    sB = s * np.sqrt(max(1.0, chi2 / gl))
    return dict(bp=-m, s=s, sB=sB, chi2=chi2, gl=gl, z=-m / sB, n=x.size)


def cargar():
    R = {}
    for h in ALT:
        c = dict(np.load(f"{DIR}/campos_h{h}.npz"))
        p = dict(np.load(f"{BASE.format(h=h)}/fig_coherencia_Cd.npz"))
        c["v"] = v_impacto(f"{BASE.format(h=h)}/bounce.dat", float(c["t_imp"]))
        c["prod"] = p
        c["idx"] = np.array([int(np.argmin(np.abs(c["t"] - t))) for t in p["t"]])
        R[h] = c
    return R


def control_log():
    """b′ del bloque 'V0 prod ancho 10 cruce dmax 15.0' de analisis_real.log."""
    txt = open(B_CONTROL_LOG, encoding="utf8").read()
    m = re.search(r"V0 prod\s+ancho 10 cruce\s+dmax 15\.0.*?b′ = ([+-][\d.]+)", txt, re.S)
    return float(m.group(1)) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=200)
    ap.add_argument("--semilla", type=int, default=20261029)
    ap.add_argument("--salida", default="data/outputs/activo/p1_escala_fuente/malla_b_prima")
    a = ap.parse_args()
    rng = np.random.default_rng(a.semilla)
    R = cargar()
    d_mid = R[ALT[0]]["d_mid"]
    L_CENS = float(d_mid[4])
    xi_de = p2.xi_de
    from ajustar_tau_th_7v_int import xi_integral

    # τ_c y ε
    TC, SV = {}, {}
    for h in ALT:
        TC[h], SV[h] = duraciones_c(h)
    v = np.array([R[h]["v"] for h in ALT]); lneps = np.log(v ** 2)
    solido = np.array([h in SOL for h in ALT])
    nombres = list(TC[ALT[0]])
    tc = {n: np.array([TC[h][n] for h in ALT]) for n in nombres}
    tsv = {n: np.array([SV[h][n] for h in ALT]) for n in SV[ALT[0]]}

    # τ_th: serie ξ (cache) y edad por (u, ancho)
    cache = {}

    def serie(h, w, est):
        if (h, w, est) not in cache:
            c = R[h]
            C = c["C"][c["idx"]][:, :, w, 0, :]
            f = xi_de if est == "cruce" else (lambda x: xi_integral(x, d_mid))
            cache[(h, w, est)] = np.array([[f(C[i, q]) for i in range(C.shape[0])] for q in range(3)])
        return cache[(h, w, est)]

    def edades(h, u):
        c = R[h]; t = c["t"][c["idx"]]
        r15 = c["prod"]["r_f"]
        sat = np.isfinite(r15) & (r15 >= np.nanmax(r15) - R_SAT_TOL)
        r_fu = p2.frente(c["perfil"], c["r_mid"], u)
        val = np.isfinite(r_fu) & (r_fu - 10.0 > 5.0)
        pend, inter, _ = p2.recta(c["t"], r_fu, val)
        return [t - (rq - inter) / pend for rq in c["R_EXT"]], sat

    def tau_th(h, est, u, w):
        E, sat = edades(h, u)
        X = serie(h, w, est)
        ee, xx = [], []
        for q in range(3):
            ok = np.isfinite(X[q]) & (E[q] >= 0) & ~sat & (E[q] <= 6.0)
            ee.append(E[q][ok]); xx.append(X[q][ok])
        return p2.ajustar_tau(np.concatenate(ee), np.concatenate(xx), est, a.nboot, rng, L=L_CENS)

    ANCHO = {1: 10, 2: 15}
    conjuntos = [("cruce", 0.15, 1)] + [(e, u, w) for e in ("cruce", "integral")
                                        for u in (0.10, 0.15, 0.20) for w in (1, 2)
                                        if (e, u, w) != ("cruce", 0.15, 1)]
    celdas, descartados = [], 0
    log = []

    def P(s=""):
        print(s); log.append(s)

    P("=" * 100)
    P(f"Malla de b′ — nboot={a.nboot}, semilla={a.semilla}, Birge aplicado a σ")
    P("=" * 100)
    P("  v       : " + " ".join(f"{x:6.3f}" for x in v))
    for n in nombres:
        P(f"  τ_c {n:<9}: " + " ".join(f"{x:6.3f}" for x in tc[n]))
    for n in tsv:
        P(f"  (sin voto) {n:<9}: " + " ".join(f"{x:6.3f}" for x in tsv[n]))
    for n in nombres:
        r = wls(lneps, np.log(tc[n]), np.full(len(ALT), 1e-3))
        P(f"  b_c[{n}] = {r['bp']:+.3f}")

    for k, (est, u, w) in enumerate(conjuntos):
        res = [tau_th(h, est, u, w) for h in ALT]
        tau = np.array([r["tau"] for r in res]); te = np.array([r["tau_err"] for r in res])
        P(f"\n  [{k + 1:2d}/12] {est:<8} u={u:.2f} ancho={ANCHO[w]:>2}   τ_th = "
          + " ".join(f"{x:5.2f}±{e:4.2f}" for x, e in zip(tau, te)))
        sy = te / tau
        for n in nombres + list(tsv):
            tcn = tc[n] if n in tc else tsv[n]
            y = np.log(tau) - np.log(tcn)
            for sub, sel in (("7", np.ones(len(ALT), bool)), ("sol4", solido)):
                r = wls(lneps[sel], y[sel], sy[sel])
                if r is None:
                    if sub == "7" and n in tc:
                        descartados += 1
                    continue
                celdas.append(dict(est=est, u=u, ancho=ANCHO[w], tc=n, sub=sub,
                                   voto=(n in tc), **r))
        if k == 0:                                      # control de implementación
            r0 = next(c for c in celdas if (c["est"], c["u"], c["ancho"], c["tc"], c["sub"])
                      == (CONTROL[0], CONTROL[1], CONTROL[2], CONTROL[3], "7"))
            ref = control_log()
            P(f"      CONTROL: b′ = {r0['bp']:+.3f} (log de P2: "
              f"{'no encontrado' if ref is None else f'{ref:+.3f}'})")
            if ref is None or abs(r0["bp"] - ref) >= 0.01:
                P("      CONTROL NO SUPERADO: se detiene (ver declaración previa).")
                guardar(a.salida, log, celdas)
                sys.exit(2)

    # ---------------------------------------------------------------- resumen
    P("\n" + "=" * 100)
    P("Resultados por celda (subconjunto principal: 7 alturas; z = b′/σ_Birge)")
    P("=" * 100)
    P(f"  {'estimador':<9}{'u':>5}{'ancho':>6}  {'τ_c':<9}{'b′':>8}{'σ_B':>7}{'z':>6}{'χ²/gl':>8}")
    for c in celdas:
        if c["sub"] == "7" and c["voto"]:
            P(f"  {c['est']:<9}{c['u']:>5.2f}{c['ancho']:>6}  {c['tc']:<9}{c['bp']:>+8.3f}"
              f"{c['sB']:>7.3f}{c['z']:>+6.1f}{c['chi2'] / c['gl']:>8.2f}")
    V = [c for c in celdas if c["sub"] == "7" and c["voto"]]
    z = np.array([c["z"] for c in V]); bp = np.array([c["bp"] for c in V])
    sB = np.array([c["sB"] for c in V])
    P("\n  --- criterio (declaración previa) ---")
    P(f"  celdas con voto: {len(V)} de 60; descartadas: {60 - len(V)}")
    P(f"  b′: rango [{bp.min():+.3f}, {bp.max():+.3f}]; media {bp.mean():+.3f}; "
      f"desv. est. entre celdas {bp.std(ddof=1):.3f}; σ_B media {sB.mean():.3f}")
    P(f"  max z = {z.max():+.1f}; min z = {z.min():+.1f}; max |z| = {np.abs(z).max():.1f}")
    P(f"  fracción con z ≥ +2: {np.mean(z >= 2):.2f};  con z ≤ −2: {np.mean(z <= -2):.2f}")
    if len(V) < 0.8 * 60:
        veredicto = "NO EVALUABLE (se descartó más del 20 % de la malla)"
    elif np.abs(z).max() >= 3:
        veredicto = "b′ NO DETERMINADO (hay al menos una celda con |z| ≥ 3)"
    elif np.abs(z).max() < 2:
        veredicto = "b′ COMPATIBLE CON 0 bajo todas las definiciones declaradas"
    else:
        veredicto = "NO CONCLUYENTE (max |z| entre 2 y 3)"
    P(f"  VEREDICTO: {veredicto}")
    P("\n  Por estimador / τ_c (max |z|):")
    for est in ("cruce", "integral"):
        P("    " + est + ": " + "  ".join(
            f"{n}={max(abs(c['z']) for c in V if c['est'] == est and c['tc'] == n):.1f}"
            for n in nombres))
    S = [c for c in celdas if c["sub"] == "sol4" and c["voto"]]
    if S:
        zs = np.array([c["z"] for c in S]); bs = np.array([c["bp"] for c in S])
        P(f"\n  EXPLORATORIO bola sólida (4 puntos): b′ en [{bs.min():+.3f}, {bs.max():+.3f}], "
          f"max |z| = {np.abs(zs).max():.1f}")
    N = [c for c in celdas if c["sub"] == "7" and not c["voto"]]
    if N:
        P("  SIN VOTO (FWHM): " + "; ".join(
            f"{c['tc']} {c['est']} u={c['u']:.2f} a={c['ancho']}: {c['bp']:+.3f} ({c['z']:+.1f}σ)"
            for c in N if (c['u'], c['ancho']) == (0.15, 10)))
    guardar(a.salida, log, celdas)


def guardar(base, log, celdas):
    os.makedirs(os.path.dirname(base), exist_ok=True)
    open(base + ".log", "w", encoding="utf8").write("\n".join(log) + "\n")
    cols = ["est", "u", "ancho", "tc", "sub", "voto", "bp", "s", "sB", "chi2", "gl", "z", "n"]
    np.savez(base + ".npz", **{k: np.array([c[k] for c in celdas]) for k in cols})
    print(f"\nlog: {base}.log\nnpz: {base}.npz")


if __name__ == "__main__":
    main()
