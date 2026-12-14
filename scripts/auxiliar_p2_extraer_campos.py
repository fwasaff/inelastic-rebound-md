"""
auxiliar_p2_extraer_campos.py — SCRIPT AUXILIAR de la etapa P2 (2026-10-15).
No forma parte de la cadena de análisis del proyecto. Declaración previa:
docs/protocolo/2026-10-15_p2_declaracion_previa.md. Informe:
docs/auditoria/2026-10-15_p2_validacion_observables.md.

Una pasada (solo lectura) por la trayectoria de una corrida profunda. Por cada frame
con t_imp <= t <= t_imp + tmax (la misma selección que fig_coherencia_Cd.npz,
tmax = 20) guarda:
  - el perfil radial de KE de la capa superior (60 bins de igual área, como el
    script de producción), para el análisis del frente con varios umbrales;
  - C(d) de los anillos fijos de radio exterior 25, 40 y 50σ y ancho 5, 10 y 15σ, con
    cinco variantes:
      V0  C_amp de producción: la función correlacion() de
          scripts/medir_coherencia_frente_estela.py, extraída literalmente por AST
          (archivo no modificado), sin submuestreo
      V1  C_amp con la media del anillo (en base local) restada
      V2  covarianza normalizada: Σ(v_i−m)·(v_j−m)/n_pares dividida por ⟨|v−m|²⟩
      V3  C_amp solo con v_z
      V4  C_amp restando el perfil azimutal medio v̄(r) (anillos de 1σ, base local)
  - n, Σ|v|², la fracción de KE en la media del anillo (f_mean) y en el campo
    axisimétrico v̄(r) (f_axi).

La base local (v_ρ, v_φ, v_z), la selección de la capa (tipo 1, z > z_top − 0.5), la
lectura en float32 y el centro de impacto (media temporal del (x, y) de la bola en
todos los frames, como leer_dump.centro_bola) son los de producción. V0 se valida
contra C_X de fig_coherencia_Cd.npz.

Uso:
  python3 scripts/auxiliar_p2_extraer_campos.py --h0 28.15
Salida: data/outputs/activo/p2_observables/campos_h<h0>.npz
"""
import argparse
import ast
import io
import os
import sys
import time
from itertools import islice
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leer_dump as ld

DT = 0.005
NBINS_R, DMAX, ND, MIN_PARES, DZ_CAPA = 60, 15.0, 60, 200, 0.5
R_EXT = (25.0, 40.0, 50.0)
ANCHOS = (5.0, 10.0, 15.0)
VARIANTES = ("V0", "V1", "V2", "V3", "V4")

d_edges = np.linspace(0, DMAX, ND + 1)
d_mid = 0.5 * (d_edges[:-1] + d_edges[1:])


def funciones_produccion(path="scripts/medir_coherencia_frente_estela.py"):
    """Extrae correlacion() y xi_de() del script de producción sin ejecutarlo."""
    src = open(path).read()
    arbol = ast.parse(src)
    defs = [n for n in arbol.body if isinstance(n, ast.FunctionDef)
            and n.name in ("correlacion", "xi_de")]
    ns = dict(np=np, d_edges=d_edges, d_mid=d_mid,
              args=SimpleNamespace(nd=ND, min_pares=MIN_PARES))
    exec(compile(ast.Module(body=defs, type_ignores=[]), path, "exec"), ns)
    return ns["correlacion"], ns["xi_de"]


def pares(P):
    """Pares i<j con d < DMAX: (i, j, bin)."""
    n = P.shape[0]
    I, J, K = [], [], []
    B = 400
    for i0 in range(0, n, B):
        i1 = min(i0 + B, n)
        dd = np.linalg.norm(P[i0:i1, None, :] - P[None, :, :], axis=2)
        ii, jj = np.nonzero(np.arange(n)[None, :] > np.arange(i0, i1)[:, None])
        k = np.digitize(dd[ii, jj], d_edges) - 1
        ok = (k >= 0) & (k < ND)
        I.append(ii[ok] + i0); J.append(jj[ok]); K.append(k[ok])
    return np.concatenate(I), np.concatenate(J), np.concatenate(K)


def c_de(I, J, K, A, w=None, var=None):
    """C(d) = Σ A_i·A_j / Σ w_i w_j  (o / (n_pares·var) si var no es None)."""
    num = np.bincount(K, weights=np.einsum("ij,ij->i", A[I], A[J]), minlength=ND)
    cnt = np.bincount(K, minlength=ND)
    if var is not None:
        den = cnt * var
    else:
        den = np.bincount(K, weights=w[I] * w[J], minlength=ND)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(cnt >= MIN_PARES, num / np.maximum(den, 1e-30), np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h0", required=True)
    ap.add_argument("--base", default="data/outputs/activo/ondas_N79_profunda_h{h}_zfull")
    ap.add_argument("--outdir", default="data/outputs/activo/p2_observables")
    ap.add_argument("--tmax", type=float, default=20.0)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    D = a.base.format(h=a.h0)
    correlacion, _ = funciones_produccion()

    t_imp = ld.t_impacto(f"{D}/bounce.dat")
    # Pasada única: se guarda la capa superior de los frames de la ventana (unos
    # 12 800 átomos por frame) y el (x, y) medio de la bola en TODOS los frames, que
    # es como centro_bola() define el centro de impacto en producción.
    capas, tiempos, bola_xy = [], [], []
    z_top = r_edges = r_mid = None
    t0 = time.time()
    with open(f"{D}/traj.lammpstrj") as f:
        while True:
            h = f.readline()
            if not h:
                break
            step = int(f.readline()); f.readline(); n = int(f.readline())
            f.readline()
            xlo, xhi = (float(v) for v in f.readline().split()[:2])
            ylo, yhi = (float(v) for v in f.readline().split()[:2])
            f.readline(); f.readline()
            t = step * DT
            txt = "".join(islice(f, n))
            dent = t_imp <= t <= t_imp + a.tmax
            cols = [1, 2, 3, 4, 5, 6, 7, 8] if (dent or z_top is None) else [1, 2, 3]
            d = pd.read_csv(io.StringIO(txt), sep=" ", header=None, usecols=cols,
                            engine="c").to_numpy().astype(np.float32)   # producción: float32
            typ = d[:, 0]
            bola_xy.append(d[typ == 2][:, 1:3].mean(axis=0))
            if z_top is None:
                z_top = float(d[typ == 1, 3].max())
                r_max = min(xhi - xlo, yhi - ylo) / 2
                r_edges = r_max * np.sqrt(np.linspace(0, 1, NBINS_R + 1))
                r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
            if dent:
                capas.append(d[(typ == 1) & (d[:, 3] > z_top - DZ_CAPA)])
                tiempos.append(t - t_imp)
    cx, cy = (float(v) for v in np.mean(bola_xy, axis=0))
    print(f"h{a.h0}: {len(bola_xy)} frames leidos, {len(capas)} en ventana, centro "
          f"({cx:.4f}, {cy:.4f}), t_imp {t_imp}  [{time.time()-t0:.0f}s]", flush=True)

    out = dict(t=tiempos, perfil=[], C=[], n=[], s2=[], f_mean=[], f_axi=[])
    for t, d in zip(tiempos, capas):
        dx, dy = d[:, 1] - cx, d[:, 2] - cy
        r2d = np.hypot(dx, dy)
        rs = np.maximum(r2d, 1e-9)
        ur, us = dx / rs, dy / rs
        vx, vy, vz = d[:, 4], d[:, 5], d[:, 6]
        V = np.stack([vx * ur + vy * us, -vx * us + vy * ur, vz], axis=1)
        P = np.stack([d[:, 1], d[:, 2]], axis=1).astype(np.float64)
        out["perfil"].append(ld.media_por_bin(r2d, d[:, 7], r_edges))

        C = np.full((len(R_EXT), len(ANCHOS), len(VARIANTES), ND), np.nan)
        nn = np.zeros((len(R_EXT), len(ANCHOS)), int)
        s2 = np.full_like(nn, np.nan, dtype=float)
        fm = np.full_like(s2, np.nan); fa = np.full_like(s2, np.nan)
        for q, re_ in enumerate(R_EXT):
            for w_, an in enumerate(ANCHOS):
                idx = np.where((r2d >= re_ - an) & (r2d <= re_))[0]
                nn[q, w_] = idx.size
                if idx.size < 200:
                    continue
                Pq, Vq = P[idx], V[idx].astype(np.float64)
                I, J, K = pares(Pq)
                C[q, w_, 0] = correlacion(Pq, V[idx])          # producción
                Vm = Vq - Vq.mean(axis=0)
                C[q, w_, 1] = c_de(I, J, K, Vm, np.linalg.norm(Vm, axis=1))
                C[q, w_, 2] = c_de(I, J, K, Vm, var=np.mean(np.sum(Vm ** 2, axis=1)))
                vzq = Vq[:, 2:3]
                C[q, w_, 3] = c_de(I, J, K, vzq, np.abs(vzq[:, 0]))
                rb = np.floor(r2d[idx]).astype(int)
                _, inv = np.unique(rb, return_inverse=True)
                vbar = np.stack([np.bincount(inv, weights=Vq[:, c]) / np.bincount(inv)
                                 for c in range(3)], axis=1)[inv]
                Va = Vq - vbar
                C[q, w_, 4] = c_de(I, J, K, Va, np.linalg.norm(Va, axis=1))
                tot = np.sum(Vq ** 2)
                s2[q, w_] = tot
                fm[q, w_] = idx.size * np.sum(Vq.mean(axis=0) ** 2) / tot
                fa[q, w_] = np.sum(vbar ** 2) / tot
        out["C"].append(C); out["n"].append(nn); out["s2"].append(s2)
        out["f_mean"].append(fm); out["f_axi"].append(fa)
        print(f"h{a.h0} t-t_imp={t:6.2f}  n(40,10)={nn[1,1]}  "
              f"f_mean={fm[0,1]:.3f} f_axi={fa[0,1]:.3f}  [{time.time()-t0:.0f}s]",
              flush=True)

    np.savez(f"{a.outdir}/campos_h{a.h0}.npz",
             **{k: np.array(v) for k, v in out.items()},
             r_edges=r_edges, r_mid=r_mid, d_mid=d_mid, R_EXT=np.array(R_EXT),
             ANCHOS=np.array(ANCHOS), VARIANTES=np.array(VARIANTES),
             t_imp=t_imp, cx=cx, cy=cy, z_top=z_top)
    print(f"guardado {a.outdir}/campos_h{a.h0}.npz  ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
