"""
ajustar_tau_th_7v_int.py — punto A.1 del plan (bitácora 2026-10-12).

Re-ajusta tau_th(v) con el estimador de ESCALA INTEGRAL
        xi_int = ∫ C_amp(d) dd        (trapecio sobre bins validos, hasta dmax)
en lugar del primer cruce por 1/e, SOBRE LOS MISMOS FOTOGRAMAS, y compara con el
estimador viejo recalculado desde el mismo .npz (fig_coherencia_Cd.npz).

Mismo modelo declarado: tau = A * eps^(-b), eps ∝ v^2. Mismos filtros que
ajustar_tau_th_robusto.cargar(): recta del frente sin frames saturados, frames
saturados excluidos, ventana edad <= EDAD_MAX. Mismo ajuste exponencial con recorte
3 sigma (reusa tobit/tobit_boot); aqui NO hay censura (xi_int no tiene primer bin
medible), asi que se anula L_CENSURA.

Regla de decision (escrita ANTES de correr, en la bitacora):
  - |b_int - b_old| < 2 sigma combinados  y  b_int/sigma >= 3  -> b > 0 es resultado
  - |b_int - b_old| >= 2 sigma combinados -> manda el integral; discrepancia = sistematico
  - b_int/sigma < 3 -> sin conclusion

DESVIACION DECLARADA: el piso de xi_int no es a_red (el del primer cruce). Se usa
como parametro fijo y se reportan DOS: (i) piso = mediana de xi_int con edad >= 4 tau
(determinado por los datos, un parametro de molestia), (ii) piso = 0. Si b no depende
de esa eleccion, no importa.

Uso:  python3 scripts/ajustar_tau_th_7v_int.py [--edad-max 6] [--nboot 300]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import ajustar_tau_th_censurado as cen
from ajustar_tau_th_robusto import BASE, R_SAT_TOL, v_impacto
from ajustar_tau_th_7v import ALTURAS, ALTA_V, ajuste_potencia

NPZ = "fig_coherencia_Cd.npz"
cen.L_CENSURA = -1e9          # sin censura para xi_int


def xi_integral(C, d_mid):
    ok = np.isfinite(C)
    if ok.sum() < 3:
        return np.nan
    return float(np.trapezoid(C[ok], d_mid[ok]))


def cargar_int(h, edad_max, estimador):
    """(edad, xi, piso_primer_cruce, t_imp) con los mismos filtros que cargar()."""
    d = np.load(f"{BASE.format(h=h)}/{NPZ}")
    t, r_f, r_fijo = d["t"], d["r_f"], d["r_fijo"]
    d_mid, a_red, t_imp = d["d_mid"], float(d["a_red"]), float(d["t_imp"])
    sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f) - R_SAT_TOL)
    buenos = np.isfinite(r_f) & ~sat
    pend, inter = np.polyfit(t[buenos], r_f[buenos], 1)
    edades, xis = [], []
    for i, r in enumerate(r_fijo):
        edad_i = t - (r - inter) / pend
        if estimador == "cruce":
            xi_i = d["XI_X"][i]
        else:
            xi_i = np.array([xi_integral(c, d_mid) for c in d["C_X"][i]])
        ok = np.isfinite(xi_i) & (edad_i >= 0) & ~sat & (edad_i <= edad_max)
        edades.append(edad_i[ok]); xis.append(xi_i[ok])
    return np.concatenate(edades), np.concatenate(xis), a_red, t_imp


def correr(estimador, piso_modo, edad_max, nboot, rng):
    filas = []
    for h in ALTURAS:
        edad, xi, a_red, t_imp = cargar_int(h, edad_max, estimador)
        if estimador == "cruce":
            piso = a_red
            cen.L_CENSURA = 1.125            # censura original
        else:
            cen.L_CENSURA = -1e9
            piso = 0.0 if piso_modo == "cero" else float(np.median(xi[edad >= 4.0]))
        tb = cen.tobit_boot(edad, xi, piso, nboot, rng)
        v = v_impacto(f"{BASE.format(h=h)}/bounce.dat", t_imp)
        filas.append(dict(h=h, v=v, piso=piso, tau=tb["tau"], tau_e=tb["tau_err"],
                          xi0=tb["xi0"], n=tb["n"], nc=tb["n_cens"]))
    return filas


def b_de(filas, sel=lambda f: True):
    s = [f for f in filas if sel(f) and np.isfinite(f["tau_e"]) and f["tau_e"] > 0]
    v = np.array([f["v"] for f in s]); tau = np.array([f["tau"] for f in s])
    te = np.array([f["tau_e"] for f in s])
    return ajuste_potencia(v, tau, te)


def tabla(nombre, filas):
    print(f"\n### {nombre}")
    print(f"{'h0':>7} {'v':>6} {'n':>4} {'cens':>5} {'piso':>6} {'tau':>16} {'xi0':>6}")
    for f in filas:
        print(f"{f['h']:>7} {f['v']:6.3f} {f['n']:4d} {f['nc']:5d} {f['piso']:6.2f} "
              f"{f['tau']:6.2f} ± {f['tau_e']:5.2f} {f['xi0']:6.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--edad-max", type=float, default=6.0)
    ap.add_argument("--nboot", type=int, default=300)
    ap.add_argument("--semilla", type=int, default=20260911)
    a = ap.parse_args()
    rng = np.random.default_rng(a.semilla)

    print("=" * 84)
    print(f"A.1 — xi integral vs primer cruce, mismos fotogramas ({NPZ}), edad <= {a.edad_max}")
    print("=" * 84)
    res = {}
    for nombre, est, pm in [("PRIMER CRUCE (viejo, Tobit)", "cruce", None),
                            ("INTEGRAL, piso = mediana(edad>=4)", "integral", "dato"),
                            ("INTEGRAL, piso = 0", "integral", "cero")]:
        res[nombre] = correr(est, pm, a.edad_max, a.nboot, rng)
        tabla(nombre, res[nombre])

    print("\n" + "=" * 84)
    print("EXPONENTE b  (tau = A eps^-b)")
    print("=" * 84)
    sels = [("todas (7)", lambda f: True),
            ("sin 140", lambda f: f["h"] != "140"),
            ("sin 109 y 140", lambda f: f["h"] not in ALTA_V)]
    bs = {}
    for nombre, filas in res.items():
        for sn, sel in sels:
            b, be, A, chi2, gl = b_de(filas, sel)
            bs[(nombre, sn)] = (b, be)
            print(f"  {nombre:<36} {sn:<14} b = {b:+.3f} ± {be:.3f} ({b/be:+.1f} σ)  "
                  f"χ²/gl = {chi2:.1f}/{gl}")
        print()

    print("REGLA DE DECISIÓN (todas las alturas, estimador viejo vs integral):")
    bo, bo_e = bs[("PRIMER CRUCE (viejo, Tobit)", "todas (7)")]
    for nombre in list(res)[1:]:
        bi, bi_e = bs[(nombre, "todas (7)")]
        dif = (bi - bo) / np.hypot(bi_e, bo_e)
        print(f"  {nombre:<36} b_int = {bi:+.3f} ± {bi_e:.3f} ({bi/bi_e:+.1f} σ)   "
              f"Δ/σ_comb = {dif:+.2f}  (conservador: ignora correlación)")


if __name__ == "__main__":
    main()
