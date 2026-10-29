"""
auxiliar_p2_1_extraer_capa.py — SCRIPT AUXILIAR de P2.1 (2026-10-15). No forma parte de
la cadena del proyecto. Declaración: docs/protocolo/2026-10-15_p2_1_declaracion_previa.md.

Una pasada (solo lectura) por la trayectoria de una corrida profunda. Guarda la capa
superior completa (tipo 1, z > z_top − 0.5, como producción) de los frames con
t_imp <= t <= t_imp + tmax: id, x, y, vx, vy, vz en float32 (cartesianas, sin
proyectar), y el centro de impacto calculado como leer_dump.centro_bola (media del
(x, y) de la bola en TODOS los frames, en float32).

Uso:   python3 scripts/auxiliar_p2_1_extraer_capa.py --h0 28.15
Salida: data/outputs/activo/p2_1_dilucion/capa_h<h0>.npz
"""
import argparse
import io
import os
import sys
import time
from itertools import islice

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leer_dump as ld

DT, DZ_CAPA = 0.005, 0.5

ap = argparse.ArgumentParser()
ap.add_argument("--h0", required=True)
ap.add_argument("--base", default="data/outputs/activo/ondas_N79_profunda_h{h}_zfull")
ap.add_argument("--outdir", default="data/outputs/activo/p2_1_dilucion")
ap.add_argument("--tmax", type=float, default=20.0)
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
D = a.base.format(h=a.h0)
t_imp = ld.t_impacto(f"{D}/bounce.dat")
t0 = time.time()
ids, X, T, bola = [], [], [], []
z_top = None
with open(f"{D}/traj.lammpstrj") as f:
    while True:
        h = f.readline()
        if not h:
            break
        step = int(f.readline()); f.readline(); n = int(f.readline())
        for _ in range(5):
            f.readline()
        t = step * DT
        txt = "".join(islice(f, n))
        dent = t_imp <= t <= t_imp + a.tmax
        cols = [0, 1, 2, 3, 4, 5, 6, 7] if (dent or z_top is None) else [1, 2, 3]
        d = pd.read_csv(io.StringIO(txt), sep=" ", header=None, usecols=cols,
                        engine="c").to_numpy()
        if len(cols) == 8:
            idv = d[:, 0].astype(np.int32); d = d[:, 1:].astype(np.float32)
        else:
            d = d.astype(np.float32)
        typ = d[:, 0]
        bola.append(d[typ == 2][:, 1:3].mean(axis=0))
        if z_top is None:
            z_top = float(d[typ == 1, 3].max())
        if dent:
            m = (typ == 1) & (d[:, 3] > z_top - DZ_CAPA)
            o = np.argsort(idv[m])
            ids.append(idv[m][o]); X.append(d[m][o][:, [1, 2, 4, 5, 6]]); T.append(t - t_imp)
cx, cy = (float(v) for v in np.mean(bola, axis=0))
same = all(np.array_equal(ids[0], x) for x in ids)
np.savez(f"{a.outdir}/capa_h{a.h0}.npz", t=np.array(T), ids=ids[0] if same else np.array(ids, dtype=object),
         X=np.array(X) if same else np.array(X, dtype=object), cx=cx, cy=cy, t_imp=t_imp,
         z_top=z_top, mismos_ids=same)
print(f"h{a.h0}: {len(bola)} frames, {len(T)} en ventana, {len(ids[0])} átomos de capa, "
      f"ids constantes={same}, centro ({cx:.4f},{cy:.4f})  [{time.time()-t0:.0f}s]")
