"""
ajustar_tau_th_7v.py — tau_th(v) con las 7 velocidades, modelo DECLARADO ANTES
de ver los datos nuevos (docs/bitacora/00_pregunta_activa.md, "Declaración
previa", 2026-10-11):

    tau_th = A * eps^(-b),   eps ∝ v^2      (test: b != 0; H1: b > 0)

Reusa sin cambios cargar() / tobit_boot() de los scripts del 2026-09-11
(mismo estimador Tobit, mismo recorte 3 sigma, misma ventana edad <= 6 tau).

Ademas hace el chequeo de la objeción 16 (¿la bola fundida cambia la fuente?)
SOLO con bounce.dat y los xi0 del ajuste (no lee dumps):
  - duración del contacto  (tiempo con Uc != 0)
  - T_eff = 2 TB / (3N-3) en el primer apogeo posterior al impacto
    (fusión de un cúmulo LJ de ~80 átomos: T* ~ 0.30-0.35)
  - xi0 (Tobit)

Uso:
    python3 scripts/ajustar_tau_th_7v.py [--edad-max 6] [--nboot 600]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from ajustar_tau_th_robusto import BASE, cargar, v_impacto
from ajustar_tau_th_censurado import tobit_boot

N_BOLA = 79
# alturas en orden de v creciente; las dos primeras del 2026-10-12 son baja v
ALTURAS = ["10", "17", "28.15", "56.93", "79.03", "109", "140"]
ALTA_V = {"109", "140"}          # candidatas a bola fundida (objeción 16)
V_FUSION_REF = 1.986             # punto sólido de referencia (h79.03)


def contacto(bounce_path):
    d = np.loadtxt(bounce_path, comments="#")
    t, z, tb, uc = d[:, 0], d[:, 1], d[:, 4], d[:, 6]
    i_min = int(np.argmin(z))   # impacto = mínimo global de Zcm (no hay 2º impacto en la ventana)
    en_contacto = np.abs(uc) > 1e-9
    idx = np.where(en_contacto)[0]
    dur = (t[idx[-1]] - t[idx[0]]) if idx.size else np.nan
    i_apo = i_min + int(np.argmax(z[i_min:]))
    t_eff = 2.0 * tb[i_apo] / (3 * N_BOLA - 3)
    return dur, t_eff, t[i_min]


def ajuste_potencia(v, tau, tau_e):
    """log tau = log A - b log eps, eps = v^2, pesos 1/sigma_log^2.
    Devuelve (b, b_err, A)."""
    x = np.log(v ** 2)
    y = np.log(tau)
    s = tau_e / tau                      # error relativo -> error en log
    w = 1.0 / s ** 2
    X = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    m, c = cov @ X.T @ (w * y)
    chi2 = float(np.sum(w * (y - (m * x + c)) ** 2))
    return -m, float(np.sqrt(cov[0, 0])), float(np.exp(c)), chi2, len(x) - 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--edad-max", type=float, default=6.0)
    ap.add_argument("--nboot", type=int, default=600)
    ap.add_argument("--semilla", type=int, default=20260911)
    args = ap.parse_args()
    rng = np.random.default_rng(args.semilla)

    filas = []
    print("=" * 86)
    print(f"tau_th(v), 7 alturas — Tobit + recorte 3σ — ventana edad <= {args.edad_max} tau")
    print("=" * 86)
    print(f"{'h0':>7} {'v_imp':>6} {'n':>4} {'cens':>5} {'out':>4} "
          f"{'tau Tobit':>16} {'xi0':>6} {'sigma':>6} | {'contacto':>8} {'T_eff':>6}")
    print("-" * 86)
    for h in ALTURAS:
        edad, xi, piso, pend, inter, t_imp, n_sat, n_t = cargar(
            h, args.edad_max, True, True)
        b = f"{BASE.format(h=h)}/bounce.dat"
        v = v_impacto(b, t_imp)
        tb = tobit_boot(edad, xi, piso, args.nboot, rng)
        dur, t_eff, _ = contacto(b)
        filas.append(dict(h=h, v=v, tau=tb["tau"], tau_e=tb["tau_err"],
                          xi0=tb["xi0"], dur=dur, t_eff=t_eff))
        print(f"{h:>7} {v:6.3f} {tb['n']:4d} {tb['n_cens']:5d} {tb['n_recortados']:4d} "
              f"{tb['tau']:6.2f} ± {tb['tau_err']:5.2f}  {tb['xi0']:6.2f} "
              f"{tb['sigma']:6.3f} | {dur:8.2f} {t_eff:6.3f}")

    def reportar(nombre, sel):
        v = np.array([f["v"] for f in filas if sel(f)])
        tau = np.array([f["tau"] for f in filas if sel(f)])
        te = np.array([f["tau_e"] for f in filas if sel(f)])
        ok = np.isfinite(tau) & np.isfinite(te) & (te > 0) & (tau > 0)
        v, tau, te = v[ok], tau[ok], te[ok]
        b, be, A, chi2, gl = ajuste_potencia(v, tau, te)
        print(f"  {nombre:<44} n={len(v)}  b = {b:+.3f} ± {be:.3f}  "
              f"({b / be:+.2f} σ)   A = {A:.2f}   χ²/gl = {chi2:.1f}/{gl}   rango v ×{v.max() / v.min():.2f}")
        return b, be

    print("\nMODELO DECLARADO  tau = A·eps^(-b):")
    reportar("todas (7)", lambda f: True)
    reportar("sin alta v (h0=109, 140)", lambda f: f["h"] not in ALTA_V)
    reportar("solo las 3 antiguas (28.15, 56.93, 79.03)",
             lambda f: f["h"] in {"28.15", "56.93", "79.03"})
    reportar("sin 140", lambda f: f["h"] != "140")

    print("\nOBJECIÓN 16 — ¿cambia la fuente a alta v?  (ref: h79.03, v=1.986)")
    ref = next(f for f in filas if f["h"] == "79.03")
    print(f"  {'h0':>7} {'v':>6} {'xi0/xi0_ref':>12} {'contacto/ref':>13} {'T_eff':>7}")
    for f in filas:
        print(f"  {f['h']:>7} {f['v']:6.3f} {f['xi0'] / ref['xi0']:12.2f} "
              f"{f['dur'] / ref['dur']:13.2f} {f['t_eff']:7.3f}")
    print("  (T* fusión cúmulo LJ ~80 átomos: 0.30–0.35)")


if __name__ == "__main__":
    main()
