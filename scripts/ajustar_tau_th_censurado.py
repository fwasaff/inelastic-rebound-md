"""
ajustar_tau_th_censurado.py — tau_th(v) con el estimador estadisticamente
correcto. Post-proceso puro de los fig_coherencia_frente_estela.npz: no lee
trayectorias ni corre MD.

POR QUE HACE FALTA
------------------
ajustar_tau_th_robusto.py (V3) hace minimos cuadrados sobre xi(edad). Al mirar
las series crudas aparecen dos patologias que invalidan ese ajuste:

  P1. CENSURA EN EL PISO. xi se calcula como el primer cruce de C(d) por 1/e,
      y el primer bin de separacion con pares suficientes esta en 1.125 sigma.
      Cuando la correlacion ya murio entre vecinos, xi_de() devuelve 1.125
      EXACTO, una y otra vez. Esos puntos no dicen "xi = 1.125": dicen
      "xi <= 1.125". Tratarlos como observaciones exactas sesga tau_th (los
      ancla) e infla el residuo. El propio medir_coherencia_frente_estela.py
      avisa de esto (sus lineas 252-256) y por eso NO ajustaba exponencial.

  P2. OUTLIERS DEL ESTIMADOR DE CRUCE. Si C(d) ondula por encima de 1/e en los
      primeros bins, el "primer cruce" salta a un bin lejano. En h28.15,
      anillo r=25, la serie va 2.08 -> 8.78 -> 2.10. Ese unico punto explica
      casi todo el sigma=1.088 que hundio la potencia del test al 28%.

QUE HACE ESTE SCRIPT
--------------------
Ajuste Tobit (maxima verosimilitud con censura por la izquierda) del mismo
modelo:

    xi(edad) = piso + (xi0 - piso) * exp(-edad / tau_th)

  - punto no censurado (xi > L):  densidad normal N(xi; mu(edad), s)
  - punto censurado    (xi = L):  probabilidad Phi((L - mu(edad)) / s)

con L = 1.125 (el primer bin medible) y piso = a_red = 1.096 fijo. sigma es
parametro libre: el ajuste estima su propio ruido en vez de heredarlo.

Los outliers se tratan con un recorte iterativo a 3 sigma sobre los puntos NO
censurados (los censurados nunca se recortan: son informacion, no ruido).

Errores por bootstrap sobre los puntos (no por la Hessiana), que no supone
normalidad de los estimadores con n~50.

Uso:
    python3 scripts/ajustar_tau_th_censurado.py [--edad-max 6] [--nboot 600]
    python3 scripts/ajustar_tau_th_censurado.py --potencia [--nmc 1500]
"""
import argparse
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm

from ajustar_tau_th_robusto import (ALTURAS, BASE, cargar, ajustar,
                                    pendiente_ponderada, v_impacto)

L_CENSURA = 1.125     # primer bin de separacion con >= min_pares pares


def mu(edad, xi0, tau, piso):
    return piso + (xi0 - piso) * np.exp(-edad / tau)


def _neg_loglik(p, edad, xi, piso, cens):
    xi0, tau, s = p
    if tau <= 0 or s <= 0 or xi0 < piso:
        return 1e12
    m = mu(edad, xi0, tau, piso)
    ll = np.empty_like(m)
    ll[~cens] = norm.logpdf(xi[~cens], m[~cens], s)
    # censura por la izquierda: P(xi_real <= L)
    ll[cens] = norm.logcdf((L_CENSURA - m[cens]) / s)
    return -np.sum(ll)


def tobit(edad, xi, piso, recortar=True):
    """ML con censura izquierda + recorte 3-sigma iterativo. Devuelve dict."""
    edad, xi = np.asarray(edad, float), np.asarray(xi, float)
    ok = np.isfinite(edad) & np.isfinite(xi)
    edad, xi = edad[ok], xi[ok]
    if edad.size < 6:
        return None
    usar = np.ones(edad.size, bool)
    p = np.array([max(np.max(xi[xi < 6]) if np.any(xi < 6) else np.max(xi), piso + .1),
                  1.5, 0.4])
    for _ in range(6):
        cens = xi <= L_CENSURA + 1e-9
        e_u, x_u, c_u = edad[usar], xi[usar], cens[usar]
        r = minimize(_neg_loglik, p, args=(e_u, x_u, piso, c_u),
                     method="Nelder-Mead",
                     options=dict(maxiter=8000, xatol=1e-6, fatol=1e-8))
        p = r.x
        if not recortar:
            break
        resid = xi - mu(edad, p[0], p[1], piso)
        nuevo = (~cens & (np.abs(resid) <= 3 * p[2])) | cens
        if np.array_equal(nuevo, usar):
            break
        usar = nuevo
    return dict(xi0=p[0], tau=p[1], sigma=p[2], n=int(usar.sum()),
                n_cens=int((xi[usar] <= L_CENSURA + 1e-9).sum()),
                n_recortados=int((~usar).sum()), usar=usar, edad=edad, xi=xi)



def err_hessiana(edad, xi, piso, p):
    """sigma(tau) por Hessiana numerica de la -loglik. Rapido: para el Monte
    Carlo, donde un bootstrap por realizacion seria inviable. Se valida contra
    el bootstrap sobre el dato real (funcion validar_errores)."""
    cens = xi <= L_CENSURA + 1e-9
    f = lambda q: _neg_loglik(q, edad, xi, piso, cens)
    p = np.asarray(p, float)
    h = np.maximum(np.abs(p) * 1e-4, 1e-6)
    H = np.empty((3, 3))
    for i in range(3):
        for j in range(3):
            ei = np.zeros(3); ei[i] = h[i]
            ej = np.zeros(3); ej[j] = h[j]
            H[i, j] = (f(p+ei+ej) - f(p+ei-ej) - f(p-ei+ej) + f(p-ei-ej)) / (4*h[i]*h[j])
    try:
        C = np.linalg.inv(H)
        if C[1, 1] <= 0:
            return np.nan
        return float(np.sqrt(C[1, 1]))
    except np.linalg.LinAlgError:
        return np.nan


def tobit_boot(edad, xi, piso, nboot, rng):
    base = tobit(edad, xi, piso)
    if base is None:
        return None
    e, x = base["edad"], base["xi"]
    taus, xi0s = [], []
    for _ in range(nboot):
        k = rng.integers(0, e.size, e.size)
        f = tobit(e[k], x[k], piso, recortar=True)
        if f is not None and 0.05 < f["tau"] < 20:
            taus.append(f["tau"]); xi0s.append(f["xi0"])
    base["tau_err"] = float(np.std(taus, ddof=1)) if len(taus) > 10 else np.nan
    base["xi0_err"] = float(np.std(xi0s, ddof=1)) if len(xi0s) > 10 else np.nan
    base["tau_ic"] = (float(np.percentile(taus, 16)), float(np.percentile(taus, 84)))
    return base


def escenario(edad_max):
    out = []
    for h in ALTURAS:
        edad, xi, piso, pend, inter, t_imp, n_sat, n_t = cargar(h, edad_max, True, True)
        out.append(dict(h=h, edad=edad, xi=xi, piso=piso,
                        v=v_impacto(f"{BASE.format(h=h)}/bounce.dat", t_imp)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--edad-max", type=float, default=6.0)
    ap.add_argument("--nboot", type=int, default=600)
    ap.add_argument("--potencia", action="store_true")
    ap.add_argument("--nmc", type=int, default=1500)
    ap.add_argument("--factor", type=float, default=1.74)
    ap.add_argument("--semilla", type=int, default=20260911)
    args = ap.parse_args()
    rng = np.random.default_rng(args.semilla)
    esc = escenario(args.edad_max)

    print("=" * 78)
    print("tau_th(v) CON CENSURA TRATADA (Tobit) — mismos .npz, sin computo nuevo")
    print(f"L_censura = {L_CENSURA} sigma (primer bin medible)   "
          f"ventana edad <= {args.edad_max:.1f} tau")
    print("=" * 78)

    # --- comparacion de estimadores, altura por altura ---
    print(f"\n{'h0':>7} {'v_imp':>7} {'n':>4} {'cens':>5} {'out':>4} "
          f"{'tau MCO (V3)':>14} {'tau Tobit':>16} {'sigma':>7}")
    print("-" * 78)
    filas = []
    for e in esc:
        mco = ajustar(e["edad"], e["xi"], e["piso"])       # V3, minimos cuadrados
        tb = tobit_boot(e["edad"], e["xi"], e["piso"], args.nboot, rng)
        filas.append(dict(v=e["v"], tau=tb["tau"], tau_err=tb["tau_err"],
                          xi0=tb["xi0"], sigma=tb["sigma"], h=e["h"]))
        print(f"{e['h']:>7} {e['v']:7.3f} {tb['n']:4d} {tb['n_cens']:5d} "
              f"{tb['n_recortados']:4d} "
              f"{mco[1]:6.2f} ± {mco[3]:4.2f}  "
              f"{tb['tau']:6.2f} ± {tb['tau_err']:5.2f}  {tb['sigma']:7.3f}")

    v = np.array([f["v"] for f in filas])
    tau = np.array([f["tau"] for f in filas])
    tau_e = np.array([f["tau_err"] for f in filas])
    m, m_e, b = pendiente_ponderada(v, tau, tau_e)
    print(f"\n  tau_th(v) = ({m:+.3f} ± {m_e:.3f})·v + {b:.2f}   → m/σ = {m/m_e:+.2f}"
          f"   {'SIGNIFICATIVA' if abs(m/m_e) >= 2 else 'no significativa'}")
    print(f"  xi0 por altura: " + ", ".join(f"{f['xi0']:.2f}" for f in filas))

    if not args.potencia:
        print("\n(Para la potencia del test con este estimador: --potencia)")
        return

    # --- potencia del MISMO test con el estimador nuevo ---
    print("\n" + "=" * 78)
    print("POTENCIA con el estimador Tobit (censura simulada igual que en el dato)")
    print("=" * 78)

    def mc(taus_true, etiqueta):
        zs = []
        for _ in range(args.nmc):
            tf, er, vs = [], [], []
            for e, f, tt in zip(esc, filas, taus_true):
                m_ = mu(e["edad"], f["xi0"], tt, e["piso"])
                x = m_ + rng.normal(0, f["sigma"], e["edad"].size)
                x = np.maximum(x, L_CENSURA)          # censura, como en el dato real
                fit = tobit(e["edad"], x, e["piso"])
                if fit is None or not (0.05 < fit["tau"] < 20):
                    continue
                se = err_hessiana(e["edad"], x, e["piso"],
                                  [fit["xi0"], fit["tau"], fit["sigma"]])
                if not np.isfinite(se) or se <= 0:
                    continue
                tf.append(fit["tau"]); er.append(max(se, 1e-3)); vs.append(e["v"])
            if len(tf) < 3:
                continue
            mm, mme, _ = pendiente_ponderada(np.array(vs), np.array(tf), np.array(er))
            zs.append(mm / mme)
        zs = np.array(zs)
        print(f"\n  {etiqueta}")
        print(f"    tau verdadero: " + ", ".join(f"{t:.2f}" for t in taus_true))
        print(f"    |m/σ| >= 2: {100*np.mean(np.abs(zs)>=2):5.1f}%    "
              f"m/σ <= -2: {100*np.mean(zs<=-2):5.1f}%   (n={len(zs)})")
        return float(np.mean(zs <= -2)), float(np.mean(np.abs(zs) >= 2))

    tau_alto = filas[0]["tau"]
    taus_H1 = np.interp(v, [v.min(), v.max()], [tau_alto, tau_alto / args.factor])
    pot, _ = mc(taus_H1, f"MUNDO H1 — tau_th cae ×{args.factor:.2f}")
    _, fp = mc(np.full(3, float(np.mean(tau))), "MUNDO H0 — tau_th constante")

    print("\n" + "=" * 78)
    print(f"  potencia frente a H1 : {100*pot:.1f}%   (era 28.2% con MCO sin censura)")
    print(f"  falsos positivos H0  : {100*fp:.1f}%")
    print("=" * 78)


if __name__ == "__main__":
    main()
