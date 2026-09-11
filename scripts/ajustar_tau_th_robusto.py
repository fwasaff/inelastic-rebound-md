"""
ajustar_tau_th_robusto.py — Re-ajuste de tau_th(v) con los controles que
exige el arbitraje interno del 2026-09-11. NO recomputa trayectorias: lee
los mismos fig_coherencia_frente_estela.npz que ajustar_tau_th.py.

Tres correcciones sobre ajustar_tau_th.py:

  C1. FRENTES REFLEJADOS. r_f se satura en el semiancho de caja (61.75 sigma)
      cuando el frente alcanza el borde y vuelve. Esos frames se excluyen del
      ajuste de xi: ahi xi SUBE en vez de bajar (es el frente reflejado
      re-coherentizando el anillo, no termalizacion).

  C2. RECTA DEL FRENTE SESGADA. pend/inter venian ajustados en el script
      original INCLUYENDO los frames saturados. En h56.93 eso son 18 de 46
      puntos pegados a r=61.75, que tiran la pendiente hacia abajo
      (4.44 vs 5.57 y 5.95 en las otras dos alturas). Como
      t_pasada = (r - inter)/pend, esa recta desplaza TODO el eje de edad de
      esa corrida. Aqui se re-ajusta la recta solo con frames no saturados.

  C3. VENTANA COMUN. El tmax del analisis fue 10 / 13 / 10 tau: la corrida
      mas rapida es la de ventana mas corta, asi que cualquier tendencia de
      tau_th con v podria ser tendencia del tmax. Se ajusta en una ventana
      comun edad <= EDAD_MAX para las tres.

Modelo (identico al original, para que la comparacion sea limpia):
    xi(edad) = piso + (xi0 - piso) * exp(-edad / tau_th),  piso = a_red fijo

Uso:
    python3 scripts/ajustar_tau_th_robusto.py [--edad-max 6.0]
"""
import argparse
import numpy as np
from scipy.optimize import curve_fit

ALTURAS = ["28.15", "56.93", "79.03"]
BASE = "data/outputs/activo/ondas_N79_profunda_h{h}_zfull"
R_SAT_TOL = 0.05   # sigma: r_f a menos de esto del maximo se considera saturado


def v_impacto(bounce_path, t_imp):
    data = np.loadtxt(bounce_path, comments="#")
    t, vcmz = data[:, 0], data[:, 2]
    return float(np.max(np.abs(vcmz[t <= t_imp])))


def decaimiento(edad, xi0, tau, piso):
    return piso + (xi0 - piso) * np.exp(-edad / tau)


def ajustar(edad, xi, piso):
    """Devuelve (xi0, tau, xi0_err, tau_err, n, R2) o None si no hay datos."""
    ok = np.isfinite(edad) & np.isfinite(xi)
    edad, xi = edad[ok], xi[ok]
    if len(edad) < 5:
        return None
    f = lambda e, xi0, tau: decaimiento(e, xi0, tau, piso)
    try:
        popt, pcov = curve_fit(f, edad, xi, p0=[float(np.max(xi)), 2.0],
                               bounds=([piso, 0.05], [50, 50]), maxfev=20000)
    except RuntimeError:
        return None
    err = np.sqrt(np.diag(pcov))
    pred = f(edad, *popt)
    ss_res = np.sum((xi - pred) ** 2)
    ss_tot = np.sum((xi - np.mean(xi)) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    return popt[0], popt[1], err[0], err[1], len(edad), r2


def pendiente_ponderada(v, tau, tau_e):
    """Regresion lineal ponderada 1/sigma^2 de tau vs v. Devuelve (m, m_err, b)."""
    w = 1.0 / np.asarray(tau_e) ** 2
    A = np.vstack([v, np.ones_like(v)]).T
    cov = np.linalg.inv(A.T @ np.diag(w) @ A)
    m, b = cov @ A.T @ np.diag(w) @ np.asarray(tau)
    return m, np.sqrt(cov[0, 0]), b


def cargar(h, edad_max, usar_recta_corregida, excluir_saturados):
    """Construye (edad, xi) apilando los 3 anillos, con los filtros pedidos."""
    d = np.load(f"{BASE.format(h=h)}/fig_coherencia_frente_estela.npz")
    t, r_f, XI_X, r_fijo = d["t"], d["r_f"], d["XI_X"], d["r_fijo"]
    a_red, t_imp = float(d["a_red"]), float(d["t_imp"])

    sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f) - R_SAT_TOL)

    if usar_recta_corregida:
        # C2: recta del frente solo con frames NO saturados
        buenos = np.isfinite(r_f) & ~sat
        pend, inter = np.polyfit(t[buenos], r_f[buenos], 1)
    else:
        pend, inter = float(d["pend"]), float(d["inter"])

    edades, xis = [], []
    for i, r in enumerate(r_fijo):
        t_pasada = (r - inter) / pend
        edad_i = t - t_pasada
        xi_i = XI_X[i]
        ok = np.isfinite(xi_i) & (edad_i >= 0)
        if excluir_saturados:                       # C1
            ok &= ~sat
        if edad_max is not None:                    # C3
            ok &= edad_i <= edad_max
        edades.append(edad_i[ok])
        xis.append(xi_i[ok])
    return (np.concatenate(edades), np.concatenate(xis), a_red, pend, inter,
            t_imp, int(sat.sum()), len(t))


def correr_variante(nombre, edad_max, recta_corr, excl_sat, verbose=True):
    filas = []
    for h in ALTURAS:
        edad, xi, piso, pend, inter, t_imp, n_sat, n_t = cargar(
            h, edad_max, recta_corr, excl_sat)
        fit = ajustar(edad, xi, piso)
        v = v_impacto(f"{BASE.format(h=h)}/bounce.dat", t_imp)
        if fit is None:
            filas.append(dict(h=h, v=v, fallo=True))
            continue
        xi0, tau, xi0_e, tau_e, n, r2 = fit
        filas.append(dict(h=h, v=v, xi0=xi0, xi0_e=xi0_e, tau=tau, tau_e=tau_e,
                          n=n, r2=r2, pend=pend, n_sat=n_sat, n_t=n_t,
                          fallo=False))
    if verbose:
        print(f"\n### {nombre}")
        print(f"{'h0':>7} {'v_imp':>7} {'c_frente':>9} {'xi0 (σ)':>14} "
              f"{'tau_th (τ)':>16} {'n':>4} {'R²':>7}")
        print("-" * 72)
        for r in filas:
            if r["fallo"]:
                print(f"{r['h']:>7} {r['v']:7.3f}   -- ajuste fallido (pocos puntos) --")
                continue
            print(f"{r['h']:>7} {r['v']:7.3f} {r['pend']:9.2f} "
                  f"{r['xi0']:6.2f} ± {r['xi0_e']:4.2f}  "
                  f"{r['tau']:6.2f} ± {r['tau_e']:4.2f}   {r['n']:4d} {r['r2']:7.3f}")
    buenas = [r for r in filas if not r["fallo"]]
    if len(buenas) >= 2:
        v = np.array([r["v"] for r in buenas])
        tau = np.array([r["tau"] for r in buenas])
        tau_e = np.array([r["tau_e"] for r in buenas])
        m, m_e, b = pendiente_ponderada(v, tau, tau_e)
        if verbose:
            print(f"  tau_th(v) = ({m:+.3f} ± {m_e:.3f})·v + {b:.2f}   "
                  f"→ m/σ = {m/m_e:+.2f}  "
                  f"{'SIGNIFICATIVA' if abs(m/m_e) >= 2 else 'no distinguible de cero'}")
        return filas, (m, m_e, b)
    return filas, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--edad-max", type=float, default=6.0,
                    help="ventana comun en edad desde el paso del frente [tau]")
    args = ap.parse_args()

    print("=" * 72)
    print("RE-AJUSTE DE tau_th(v) CON CONTROLES  (ventana comun + sin frentes reflejados)")
    print(f"ventana comun: edad <= {args.edad_max:.1f} tau    "
          f"saturacion: r_f >= r_max - {R_SAT_TOL} sigma")
    print("=" * 72)

    # Diagnostico de cuanto pesa cada patologia
    print("\n### Diagnostico de la recta del frente")
    print(f"{'h0':>7} {'frames':>7} {'saturados':>10} {'c_orig':>8} {'c_corr':>8} {'Δ%':>7}")
    print("-" * 52)
    for h in ALTURAS:
        d = np.load(f"{BASE.format(h=h)}/fig_coherencia_frente_estela.npz")
        t, r_f = d["t"], d["r_f"]
        sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f) - R_SAT_TOL)
        buenos = np.isfinite(r_f) & ~sat
        pc, _ = np.polyfit(t[buenos], r_f[buenos], 1)
        po = float(d["pend"])
        print(f"{h:>7} {len(t):7d} {sat.sum():10d} {po:8.2f} {pc:8.2f} "
              f"{100*(pc-po)/po:+7.1f}")

    variantes = [
        ("V0  original (como ajustar_tau_th.py)", None, False, False),
        ("V1  + sin frentes reflejados (C1)",     None, False, True),
        ("V2  + recta del frente corregida (C1+C2)", None, True, True),
        ("V3  + ventana comun (C1+C2+C3)  ← el ajuste bueno",
         args.edad_max, True, True),
    ]
    resumen = []
    for nombre, em, rc, es in variantes:
        filas, pend = correr_variante(nombre, em, rc, es)
        resumen.append((nombre, filas, pend))

    print("\n" + "=" * 72)
    print("RESUMEN — pendiente de tau_th(v) en cada variante")
    print("=" * 72)
    print(f"{'variante':<45} {'m (τ/(σ/τ))':>16} {'m/σ':>7}")
    for nombre, _, pend in resumen:
        if pend is None:
            print(f"{nombre:<45}        -- sin ajuste --")
            continue
        m, m_e, _ = pend
        print(f"{nombre:<45} {m:+7.3f} ± {m_e:5.3f} {m/m_e:+7.2f}")
    return resumen


if __name__ == "__main__":
    main()
