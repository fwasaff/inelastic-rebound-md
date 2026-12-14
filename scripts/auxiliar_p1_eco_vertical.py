"""
auxiliar_p1_eco_vertical.py — SCRIPT AUXILIAR de P1/P3 (2026-10-29). Sin MD.
Declaración previa: docs/protocolo/2026-10-29_eco_vertical_declaracion_previa.md

Parte A: velocidad vertical medida del pulso (tiempo del máximo de KE por plano z).
Parte B: efecto sobre b y b′ de excluir los puntos de ajuste de τ_th posteriores al eco
         del fondo (cortes A sin corte, B nominal, C con margen de 1 τ, D con la c medida).

Uso:  python3 scripts/auxiliar_p1_eco_vertical.py [--nboot 200]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import auxiliar_p1_malla_b_prima as mg
import auxiliar_p2_analisis_real as p2
from ajustar_tau_th_7v_int import xi_integral
from ajustar_tau_th_robusto import R_SAT_TOL

ALT, BASE = p2.ALTURAS, p2.BASE
C_L_CALC, D_EJE = 9.534, 57.34
U, W_ANCHO = 0.15, 1                      # umbral 0.15, anillo de 10σ (índice 1)
MARGEN = 1.0


def parte_a(P):
    """c vertical por corrida: ajuste lineal t_pico(d) en d ∈ [10, 45] σ."""
    P("=" * 96)
    P("PARTE A — velocidad vertical medida (máximo de KE por plano, antes de cualquier eco)")
    P("=" * 96)
    P(f"  {'altura':>7} {'v':>6} {'planos':>7} {'c [σ/τ]':>9} {'± σ_c':>7} {'c/9.534':>8} "
      f"{'c/8.28':>7}  lectura")
    res = {}
    for h in ALT:
        d = np.load(f"{BASE.format(h=h)}/fig_eco_fondo.npz")
        KE, t, z = d["KE_zt"], d["t_rel"], d["z_mid"]
        z_top = z[int(d["k_top"])]
        prof = z_top - z
        pt, dd = [], []
        for k in range(len(z)):
            if not (10.0 <= prof[k] <= 45.0) or not np.isfinite(KE[k]).any():
                continue
            lim = 0.95 * (2 * D_EJE - prof[k]) / C_L_CALC
            m = t < lim
            if m.sum() < 5:
                continue
            pt.append(t[m][int(np.argmax(np.nan_to_num(KE[k][m])))]); dd.append(prof[k])
        pt, dd = np.array(pt), np.array(dd)
        A = np.vstack([dd, np.ones_like(dd)]).T
        (s, t0), res_, *_ = np.linalg.lstsq(A, pt, rcond=None)
        n = dd.size
        s2 = np.sum((pt - A @ np.array([s, t0])) ** 2) / (n - 2)
        se = np.sqrt(s2 / np.sum((dd - dd.mean()) ** 2))
        c, sc = 1 / s, se / s ** 2
        v = p2.v_impacto(f"{BASE.format(h=h)}/bounce.dat", float(d["t_imp"])) if "t_imp" in d.files else np.nan
        if abs(c - C_L_CALC) < 2 * sc and abs(c / C_L_CALC - 1) < 0.05:
            lec = "consistente con 9.534"
        elif abs(c - 8.28) < 2 * sc and abs(c / 8.28 - 1) < 0.05:
            lec = "apoya 8.28"
        else:
            lec = "ni una ni otra"
        P(f"  {h:>7} {v:6.3f} {n:7d} {c:9.3f} {sc:7.3f} {c / C_L_CALC:8.3f} {c / 8.28:7.3f}  {lec}")
        res[h] = (c, sc)
    cs = np.array([r[0] for r in res.values()])
    P(f"\n  mediana de c = {np.median(cs):.3f} σ/τ (rango {cs.min():.3f}–{cs.max():.3f})")
    return float(np.median(cs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=200)
    ap.add_argument("--semilla", type=int, default=20261029)
    ap.add_argument("--salida", default="data/outputs/activo/p1_escala_fuente/eco_vertical.log")
    a = ap.parse_args()
    log = []

    def P(s=""):
        print(s); log.append(s)

    c_med = parte_a(P)

    R = mg.cargar()
    d_mid = R[ALT[0]]["d_mid"]; L_CENS = float(d_mid[4])
    rng = np.random.default_rng(a.semilla)
    v = np.array([R[h]["v"] for h in ALT]); lneps = np.log(v ** 2)
    teff = np.array([mg.duraciones_c(h)[0]["tau_eff"] for h in ALT])
    cache = {}

    def serie(h, est):
        if (h, est) not in cache:
            c = R[h]
            C = c["C"][c["idx"]][:, :, W_ANCHO, 0, :]
            f = p2.xi_de if est == "cruce" else (lambda x: xi_integral(x, d_mid))
            cache[(h, est)] = np.array([[f(C[i, q]) for i in range(C.shape[0])] for q in range(3)])
        return cache[(h, est)]

    def edades(h):
        c = R[h]; t = c["t"][c["idx"]]
        r15 = c["prod"]["r_f"]
        sat = np.isfinite(r15) & (r15 >= np.nanmax(r15) - R_SAT_TOL)
        r_fu = p2.frente(c["perfil"], c["r_mid"], U)
        val = np.isfinite(r_fu) & (r_fu - 10.0 > 5.0)
        pend, inter, _ = p2.recta(c["t"], r_fu, val)
        return t, [t - (rq - inter) / pend for rq in c["R_EXT"]], sat

    def tau_corte(h, est, c_eco, margen):
        t, E, sat = edades(h)
        X = serie(h, est)
        rho = R[h]["R_EXT"] - 5.0
        ee, xx, quita = [], [], []
        for q in range(3):
            base = np.isfinite(X[q]) & (E[q] >= 0) & ~sat & (E[q] <= 6.0)
            if c_eco is None:
                ok = base
            else:
                t_eco = np.sqrt(rho[q] ** 2 + (2 * D_EJE) ** 2) / c_eco - margen
                ok = base & (t <= t_eco)
            quita.append(int(base.sum() - ok.sum()))
            ee.append(E[q][ok]); xx.append(X[q][ok])
        e, x = np.concatenate(ee), np.concatenate(xx)
        if e.size < 6:
            return dict(tau=np.nan, tau_err=np.nan), quita
        return p2.ajustar_tau(e, x, est, a.nboot, rng, L=L_CENS), quita

    cortes = [("A sin corte", None, 0.0),
              ("B nominal c=9.534", C_L_CALC, 0.0),
              ("C nominal, margen 1 τ", C_L_CALC, MARGEN),
              (f"D c medida={c_med:.3f}", c_med, 0.0)]
    P("\n" + "=" * 96)
    P(f"PARTE B — b y b′ con cortes por eco (primer cruce / integral; u={U}, anillo 10σ; "
      f"nboot={a.nboot})")
    P("=" * 96)
    P("  t_eco(ρ) con c=9.534: " + "  ".join(
        f"ρ={r:.0f}: {np.sqrt(r**2 + (2*D_EJE)**2) / C_L_CALC:.2f} τ" for r in (20, 35, 45)))
    verdes = {}
    for est in ("cruce", "integral"):
        P(f"\n  --- estimador {est} ---")
        base_b = None
        for nom, c_eco, mar in cortes:
            res, quitados = [], []
            for h in ALT:
                r, q = tau_corte(h, est, c_eco, mar)
                res.append(r); quitados.append(q)
            tau = np.array([r["tau"] for r in res]); te = np.array([r["tau_err"] for r in res])
            invalid = int(np.sum(~np.isfinite(tau) | ~np.isfinite(te)))
            sy = te / tau
            fb = mg.wls(lneps, np.log(tau), sy)
            fp = mg.wls(lneps, np.log(tau / teff), sy)
            P(f"\n    {nom}")
            P("      τ_th  : " + " ".join(f"{x:5.2f}" for x in tau))
            P("      quita : " + " ".join(f"{sum(q):5d}" for q in quitados)
              + f"   (total {sum(sum(q) for q in quitados)}; por anillo "
              + "/".join(str(sum(q[i] for q in quitados)) for i in range(3)) + ")")
            if fb is None or invalid > 2:
                P(f"      NO EVALUABLE ({invalid} alturas sin τ válido)")
                verdes[(est, nom)] = None
                continue
            P(f"      b  = {fb['bp']:+.3f} ± {fb['sB']:.3f} ({fb['z']:+.1f}σ)   "
              f"b′ = {fp['bp']:+.3f} ± {fp['sB']:.3f} ({fp['z']:+.1f}σ)   alturas sin τ: {invalid}")
            if base_b is None:
                base_b = (fb['bp'], fb['sB'])
            verdes[(est, nom)] = (fb['bp'], fb['sB'], fb['bp'] - base_b[0], (fb['bp'] - base_b[0]) / base_b[1])

    P("\n" + "=" * 96)
    P("Regla de lectura (declaración previa): |Δb| < 1 σ_b(A) en B, C y D, ambos estimadores")
    P("=" * 96)
    mueve, noeval = False, False
    for (est, nom), r in verdes.items():
        if nom.startswith("A"):
            continue
        if r is None:
            P(f"  {est:<8} {nom:<24} NO EVALUABLE"); noeval = True
        else:
            P(f"  {est:<8} {nom:<24} Δb = {r[2]:+.3f}  ({r[3]:+.2f} σ_b(A))")
            mueve |= abs(r[3]) >= 1.0
    if mueve:
        veredicto = "b ES SENSIBLE AL ECO: manda el ajuste con corte (reportar ambos)"
    elif noeval:
        veredicto = "EL ECO NO MUEVE b donde es evaluable; algún corte no es evaluable"
    else:
        veredicto = "EL ECO NO MUEVE b (|Δb| < 1 σ_b(A) en todos los cortes y estimadores)"
    P(f"\n  VEREDICTO: {veredicto}")
    os.makedirs(os.path.dirname(a.salida), exist_ok=True)
    open(a.salida, "w", encoding="utf8").write("\n".join(log) + "\n")
    print(f"\nlog: {a.salida}")


if __name__ == "__main__":
    main()
