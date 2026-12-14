"""
sensibilidad_tau_th.py — ¿Este instrumento PODRIA ver H1 si H1 fuera cierta?

El re-ajuste con controles (ajustar_tau_th_robusto.py, variante V3) da una
pendiente tau_th(v) = -0.53 +/- 0.69, no distinguible de cero. Eso NO permite
concluir H0 todavia: puede ser que el instrumento no tenga resolucion. El
dump es cada 0.25 tau sobre una caida de ~1.5 tau -- unos 6 puntos utiles por
anillo -- y son solo 3 velocidades.

Este script mide la POTENCIA del test por Monte Carlo, sin computo nuevo de MD:

  - Toma el muestreo real de edad de cada altura (los mismos puntos que entran
    en V3) y el ruido real (sigma de los residuos del ajuste V3).
  - INYECTA un mundo H1: tau_th que cae un factor FACTOR a lo largo del rango
    de v medido (1.14 -> 1.99, un factor 1.74 en velocidad).
  - Genera N_MC realizaciones sinteticas, re-ajusta cada una con exactamente
    el mismo procedimiento, y cuenta que fraccion habria sido detectada con
    el criterio |m/sigma| >= 2.

  - Repite con un mundo H0 (tau_th constante) para medir la tasa de falsos
    positivos del mismo criterio.

Si la potencia frente a H1 es baja, el resultado plano de V3 es "no sabemos",
no "H0". Ese es justamente el numero que falta para poder escribir una
conclusion.

Uso:
    python3 scripts/sensibilidad_tau_th.py [--factor 1.74] [--nmc 2000]
"""
import argparse
import numpy as np

from ajustar_tau_th_robusto import (ALTURAS, BASE, cargar, ajustar,
                                    pendiente_ponderada, v_impacto,
                                    decaimiento)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--factor", type=float, default=1.74,
                    help="cuanto CAE tau_th entre la v mas baja y la mas alta bajo H1")
    ap.add_argument("--nmc", type=int, default=2000)
    ap.add_argument("--edad-max", type=float, default=6.0)
    ap.add_argument("--semilla", type=int, default=20260911)
    args = ap.parse_args()
    rng = np.random.default_rng(args.semilla)

    # --- 1. Reconstruir el escenario real: muestreo, ruido, contraste ---
    esc = []
    for h in ALTURAS:
        edad, xi, piso, pend, inter, t_imp, n_sat, n_t = cargar(
            h, args.edad_max, True, True)
        ok = np.isfinite(edad) & np.isfinite(xi)
        edad, xi = edad[ok], xi[ok]
        fit = ajustar(edad, xi, piso)
        xi0, tau, _, _, n, r2 = fit
        resid = xi - decaimiento(edad, xi0, tau, piso)
        esc.append(dict(h=h, edad=edad, piso=piso, xi0=xi0, tau_obs=tau,
                        sigma=float(np.std(resid, ddof=2)), n=n, r2=r2,
                        v=v_impacto(f"{BASE.format(h=h)}/bounce.dat", t_imp)))

    print("=" * 74)
    print("POTENCIA DEL TEST tau_th(v) — ¿veriamos H1 si H1 fuera cierta?")
    print("=" * 74)
    print(f"\n### Instrumento real por altura (variante V3)")
    print(f"{'h0':>7} {'v_imp':>7} {'n pts':>6} {'contraste':>10} {'ruido σ':>9} "
          f"{'σ/contraste':>12} {'tau_obs':>8}")
    print("-" * 68)
    for e in esc:
        contraste = e["xi0"] - e["piso"]
        print(f"{e['h']:>7} {e['v']:7.3f} {e['n']:6d} {contraste:10.2f} "
              f"{e['sigma']:9.3f} {e['sigma']/contraste:12.2f} {e['tau_obs']:8.2f}")

    v = np.array([e["v"] for e in esc])

    def monte_carlo(taus_verdaderos, etiqueta):
        """Genera nmc mundos sinteticos con esos tau y devuelve (m, m/sigma)."""
        ms, zs = [], []
        for _ in range(args.nmc):
            taus_fit, errs, vs = [], [], []
            for e, tau_true in zip(esc, taus_verdaderos):
                xi_syn = (decaimiento(e["edad"], e["xi0"], tau_true, e["piso"])
                          + rng.normal(0, e["sigma"], size=e["edad"].size))
                fit = ajustar(e["edad"], xi_syn, e["piso"])
                if fit is None:
                    continue
                taus_fit.append(fit[1]); errs.append(fit[3]); vs.append(e["v"])
            if len(taus_fit) < 3:
                continue
            errs = np.clip(errs, 1e-3, None)
            m, m_e, _ = pendiente_ponderada(np.array(vs), np.array(taus_fit), errs)
            ms.append(m); zs.append(m / m_e)
        ms, zs = np.array(ms), np.array(zs)
        det = np.mean(np.abs(zs) >= 2)
        det_signo = np.mean(zs <= -2)
        print(f"\n### {etiqueta}")
        print(f"  tau_th verdadero por altura: "
              + ", ".join(f"{t:.2f}" for t in taus_verdaderos))
        print(f"  m recuperada  : {np.median(ms):+.3f}  "
              f"[p16,p84] = [{np.percentile(ms,16):+.3f}, {np.percentile(ms,84):+.3f}]")
        print(f"  |m/σ| >= 2    : {100*det:5.1f}%   "
              f"(y con el signo correcto, m/σ <= -2: {100*det_signo:5.1f}%)")
        return det, det_signo

    # --- 2. Mundo H1: tau_th cae un factor `factor` a lo largo del rango de v ---
    # Anclado al tau_obs de la altura mas baja, que es el menos comprometido
    # por el modelo (es donde H0 y H1 coinciden).
    tau_alto = esc[0]["tau_obs"]
    tau_bajo = tau_alto / args.factor
    taus_H1 = np.interp(v, [v.min(), v.max()], [tau_alto, tau_bajo])
    pot, pot_signo = monte_carlo(taus_H1,
        f"MUNDO H1 — tau_th cae ×{args.factor:.2f} entre v={v.min():.2f} y v={v.max():.2f}")

    # --- 3. Mundo H0: tau_th constante (media ponderada de lo observado) ---
    tau_const = float(np.mean([e["tau_obs"] for e in esc]))
    fp, _ = monte_carlo(np.full(3, tau_const),
        f"MUNDO H0 — tau_th constante = {tau_const:.2f} tau")

    # --- 4. Veredicto ---
    print("\n" + "=" * 74)
    print("VEREDICTO")
    print("=" * 74)
    print(f"  potencia frente a H1 (×{args.factor:.2f}) : {100*pot_signo:.1f}%")
    print(f"  falsos positivos bajo H0            : {100*fp:.1f}%")
    if pot_signo < 0.80:
        print(f"\n  El instrumento detectaria H1 solo el {100*pot_signo:.0f}% de las veces.")
        print("  => El resultado plano de V3 NO es evidencia de H0. Es falta de")
        print("     resolucion. Concluir H0 con estos datos seria un error de tipo II.")
    else:
        print("\n  El instrumento SI tiene resolucion para ver H1. Un resultado plano")
        print("  es entonces evidencia real contra H1.")


if __name__ == "__main__":
    main()
