"""
ajustar_tau_th_7v_bloques.py — punto A.3 del plan (bitácora 2026-10-12).

Barras de error de tau_th y de b por BOOTSTRAP POR BLOQUES de fotogramas.

Por qué: el bootstrap anterior remuestrea PUNTOS (edad, xi) como si fueran
independientes. Pero los fotogramas consecutivos de una trayectoria determinista
estan correlacionados en el tiempo, y los 3 anillos fijos de una misma corrida
estan correlacionados entre si (misma onda). Eso subestima sigma.

Aqui se remuestrean BLOQUES CONTIGUOS de fotogramas (bloque movil de L fotogramas,
dump cada 0.25 tau -> L=4 es 1 tau, L=8 es 2 tau, comparable a tau_th). El MISMO
indice de fotograma se toma para los 3 anillos (conserva la dependencia entre
anillos). Cada replica reajusta tau_th en cada altura (mismo ajuste Tobit +
recorte 3 sigma de los scripts anteriores), y luego b por regresion en log con
pesos FIJOS 1/(sigma_log)^2 (sigma_log = std de tau en las replicas / tau).
sigma_b se toma de la desviacion estandar de b sobre las replicas, que ya incluye
la variabilidad de cada tau_th. Las alturas son corridas independientes: sus
replicas se emparejan al azar.

Estimadores: PRIMER CRUCE (viejo, censura 1.125) e INTEGRAL (piso = mediana(edad>=4)
y piso = 0), igual que A.1. L=0 reproduce el bootstrap por puntos como control.

Uso:  python3 scripts/ajustar_tau_th_7v_bloques.py [--nboot 500] [--bloques 0 4 8]
"""
import argparse
import os
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import ajustar_tau_th_censurado as cen
from ajustar_tau_th_robusto import BASE, R_SAT_TOL, v_impacto
from ajustar_tau_th_7v import ALTURAS, ALTA_V
from ajustar_tau_th_7v_int import NPZ, xi_integral

EDAD_MAX = 6.0


def frames_por_anillo(h, estimador):
    """Devuelve edad[anillo, frame], xi[anillo, frame], ok[anillo, frame], a_red, t_imp
    con los mismos filtros que cargar_int()."""
    d = np.load(f"{BASE.format(h=h)}/{NPZ}")
    t, r_f, r_fijo = d["t"], d["r_f"], d["r_fijo"]
    d_mid, a_red, t_imp = d["d_mid"], float(d["a_red"]), float(d["t_imp"])
    sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f) - R_SAT_TOL)
    buenos = np.isfinite(r_f) & ~sat
    pend, inter = np.polyfit(t[buenos], r_f[buenos], 1)
    E, X, OK = [], [], []
    for i, r in enumerate(r_fijo):
        edad_i = t - (r - inter) / pend
        if estimador == "cruce":
            xi_i = d["XI_X"][i].astype(float)
        else:
            xi_i = np.array([xi_integral(c, d_mid) for c in d["C_X"][i]])
        ok = np.isfinite(xi_i) & (edad_i >= 0) & ~sat & (edad_i <= EDAD_MAX)
        E.append(edad_i); X.append(xi_i); OK.append(ok)
    return np.array(E), np.array(X), np.array(OK), a_red, t_imp


def ajustar_tau(edad, xi, piso, censura):
    cen.L_CENSURA = censura
    f = cen.tobit(edad, xi, piso)
    if f is None or not (0.05 < f["tau"] < 20):
        return np.nan
    return f["tau"]


def tarea(arg):
    h, nombre, estimador, pmodo, L, nboot, semilla = arg
    E, X, OK, a_red, _ = frames_por_anillo(h, estimador)
    nt = E.shape[1]
    if estimador == "cruce":
        piso, censura = a_red, 1.125
    else:
        censura = -1e9
        piso = 0.0 if pmodo == "cero" else float(np.median(X[OK & (E >= 4.0)]))
    rng = np.random.default_rng(semilla)

    def juntar(idx):
        e = E[:, idx][OK[:, idx]]
        x = X[:, idx][OK[:, idx]]
        return e, x

    tau0 = ajustar_tau(*juntar(np.arange(nt)), piso, censura)
    taus = np.full(nboot, np.nan)
    for k in range(nboot):
        if L == 0:                                   # control: por puntos
            e0, x0 = juntar(np.arange(nt))
            j = rng.integers(0, e0.size, e0.size)
            e, x = e0[j], x0[j]
        else:                                        # bloques moviles de fotogramas
            nb = int(np.ceil(nt / L))
            ini = rng.integers(0, nt - L + 1, nb)
            idx = (ini[:, None] + np.arange(L)[None, :]).ravel()[:nt]
            e, x = juntar(idx)
        if e.size >= 6:
            taus[k] = ajustar_tau(e, x, piso, censura)
    return (h, nombre, L, tau0, taus)


def b_ponderado(v, tau, w):
    x = np.log(v ** 2); y = np.log(tau)
    X = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    m, _ = cov @ X.T @ (w * y)
    return -m, float(np.sqrt(cov[0, 0]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=500)
    ap.add_argument("--bloques", type=int, nargs="+", default=[0, 4, 8])
    ap.add_argument("--semilla", type=int, default=20261012)
    ap.add_argument("--procesos", type=int, default=6)
    a = ap.parse_args()

    ests = [("cruce", "cruce", None), ("integral(piso=dato)", "integral", "dato"),
            ("integral(piso=0)", "integral", "cero")]
    ss = np.random.SeedSequence(a.semilla)
    tareas = []
    for nombre, est, pm in ests:
        for L in a.bloques:
            for h in ALTURAS:
                tareas.append((h, nombre, est, pm, L, a.nboot,
                               int(ss.spawn(1)[0].generate_state(1)[0])))
    with Pool(a.procesos) as pool:
        salidas = pool.map(tarea, tareas, chunksize=1)

    R = {}
    for h, nombre, L, tau0, taus in salidas:
        R[(nombre, L, h)] = (tau0, taus)
    v = {h: v_impacto(f"{BASE.format(h=h)}/bounce.dat",
                      float(np.load(f"{BASE.format(h=h)}/{NPZ}")["t_imp"])) for h in ALTURAS}

    print("=" * 92)
    print(f"A.3 — bootstrap por bloques de fotogramas   nboot={a.nboot}   edad <= {EDAD_MAX}")
    print("=" * 92)
    sels = [("todas (7)", lambda h: True), ("sin 140", lambda h: h != "140"),
            ("sin 109 y 140", lambda h: h not in ALTA_V),
            # EXPLORATORIO (declarado en la bitácora tras B.4): bola sólida, v <= 1.67
            ("solido (4)", lambda h: h in {"10", "17", "28.15", "56.93"})]
    for nombre, _, _ in ests:
        print(f"\n### {nombre}\n  sigma(tau) por altura:")
        print(f"  {'L':>3} " + " ".join(f"{h:>8}" for h in ALTURAS))
        for L in a.bloques:
            print(f"  {L:>3} " + " ".join(
                f"{np.nanstd(R[(nombre, L, h)][1], ddof=1):8.3f}" for h in ALTURAS))
        print("  b = +/- sigma_b (std sobre replicas)   [pesos fijos del propio L]")
        for L in a.bloques:
            for sn, sel in sels:
                hs = [h for h in ALTURAS if sel(h)]
                vv = np.array([v[h] for h in hs])
                tau0 = np.array([R[(nombre, L, h)][0] for h in hs])
                T = np.array([R[(nombre, L, h)][1] for h in hs])    # (alturas, nboot)
                se = np.nanstd(T, axis=1, ddof=1)
                w = (tau0 / se) ** 2
                b0, b_an = b_ponderado(vv, tau0, w)
                ok = np.all(np.isfinite(T), axis=0)
                bs = np.array([b_ponderado(vv, T[:, k], w)[0] for k in np.where(ok)[0]])
                sb = float(np.std(bs, ddof=1))
                print(f"   L={L:<2} {sn:<14} b = {b0:+.3f}   sigma_b(replicas) = {sb:.3f} "
                      f"-> {b0 / sb:+.1f} σ   [sigma analítico {b_an:.3f}]   "
                      f"(n_rep={ok.sum()})")


if __name__ == "__main__":
    main()
