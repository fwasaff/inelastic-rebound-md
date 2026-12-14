"""
auxiliar_p1_fuerza_directa.py — SCRIPT AUXILIAR de la etapa P1 (2026-10-15).
No forma parte de la cadena de análisis del proyecto; solo valida la
reconstrucción de la fuerza de contacto usada en P1
(docs/auditoria/2026-10-15_p1_escala_fuente.md, declaración D-003 en
docs/protocolo/decisions.md).

Qué hace (solo lectura de datos existentes):
  Para cada fotograma del dump en la ventana del contacto, calcula DIRECTAMENTE la
  fuerza vertical que la superficie ejerce sobre la bola,
        F_dir,z = Σ_{i∈bola} Σ_{k∈sup, r_ik<2.5} 48 r_ik^-13 · (z_i − z_k)/r_ik ,
  con el potencial bola–superficie del input (tabla de 4 r^-12, c_ps = 0, sin shift,
  corte 2.5σ; ver scripts/gen_tabla_repulsiva.py), y la energía
        Uc_dir = Σ 4 r_ik^-12 ,
  que debe coincidir con la columna Uc de bounce.dat en los instantes comunes
  (control de que se están leyendo bien los átomos y el potencial).

Salida: <outdir>/fuerza_directa_h<h0>.npz  (t_rel, Fz_dir, Uc_dir, n_pares)

Uso:
  python3 scripts/auxiliar_p1_fuerza_directa.py --h0 28.15 \
      --outdir data/outputs/activo/p1_escala_fuente
"""
import argparse
import io
import os
from itertools import islice

import numpy as np
import pandas as pd

RC = 2.5
DT = 0.005

ap = argparse.ArgumentParser()
ap.add_argument("--h0", required=True)
ap.add_argument("--base", default="data/outputs/activo/ondas_N79_profunda_h{h}_zfull")
ap.add_argument("--outdir", default="data/outputs/activo/p1_escala_fuente")
ap.add_argument("--tmin", type=float, default=-3.5, help="t - t_imp minimo [tau]")
ap.add_argument("--tmax", type=float, default=4.0, help="t - t_imp maximo [tau]")
a = ap.parse_args()

D = a.base.format(h=a.h0)
b = np.loadtxt(f"{D}/bounce.dat", comments="#")
t_imp = float(b[np.argmin(b[:, 1]), 0])

out_t, out_F, out_U, out_n = [], [], [], []
with open(f"{D}/traj.lammpstrj") as f:
    while True:
        h = f.readline()
        if not h:
            break
        step = int(f.readline()); f.readline(); n = int(f.readline())
        for _ in range(5):
            f.readline()
        tr = step * DT - t_imp
        if tr < a.tmin - 1e-9:
            for _ in islice(f, n):
                pass
            continue
        if tr > a.tmax + 1e-9:
            break
        txt = "".join(islice(f, n))
        d = pd.read_csv(io.StringIO(txt), sep=" ", header=None, usecols=[1, 2, 3, 4],
                        engine="c").to_numpy(dtype=np.float64)
        typ, P = d[:, 0], d[:, 1:4]
        B = P[typ == 2]
        S = P[typ == 1]
        lo, hi = B.min(axis=0) - RC, B.max(axis=0) + RC
        m = np.all((S >= lo) & (S <= hi), axis=1)
        S = S[m]
        dv = B[:, None, :] - S[None, :, :]                     # bola - superficie
        r = np.linalg.norm(dv, axis=2)
        ok = r < RC
        rr = r[ok]
        Fz = np.sum(48.0 * rr ** -13 * dv[..., 2][ok] / rr)
        U = np.sum(4.0 * rr ** -12)
        out_t.append(tr); out_F.append(Fz); out_U.append(U); out_n.append(int(ok.sum()))
        print(f"h{a.h0} t-t_imp={tr:6.2f}  Fz_dir={Fz:10.4f}  Uc_dir={U:10.5f}  pares={ok.sum()}",
              flush=True)

os.makedirs(a.outdir, exist_ok=True)
np.savez(f"{a.outdir}/fuerza_directa_h{a.h0}.npz", t_rel=np.array(out_t),
         Fz_dir=np.array(out_F), Uc_dir=np.array(out_U), n_pares=np.array(out_n),
         t_imp=t_imp)
print("listo", a.h0)
