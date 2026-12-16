"""
extraer_corte_lineaB.py — Extrae de traj.lammpstrj una lámina vertical de 3 σ por el punto de
impacto (perpendicular a y), con los átomos de la bola, para las animaciones de la línea B
(scripts/render_lineaB_ovito.py). Una sola lectura del dump de 8 GB; la salida pesa ~30 MB.

Uso:  python3 scripts/extraer_corte_lineaB.py h10 h140
Salida: data/outputs/activo/ondas_N79_profunda_{run}_zfull/corte_y.npz
        (pasos, ids, tipo, pos (T, n, 3) float32, vz (T, n) float32, cx, cy, ztop)
"""
import io
import sys
from itertools import islice
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ESPESOR = 3.0
ID_MAX_LOSA = 1036840


def cuadros(path):
    with open(path, "rb") as f:
        while True:
            if not f.readline():
                return
            paso = int(f.readline())
            f.readline()
            n = int(f.readline())
            for _ in range(5):
                f.readline()
            blob = b"".join(islice(f, n))
            df = pd.read_csv(io.BytesIO(blob), sep=" ", header=None, usecols=[0, 2, 3, 4, 7],
                             names=["id", "x", "y", "z", "vz"], dtype={"id": np.int64})
            yield paso, df.sort_values("id", kind="stable").reset_index(drop=True)


def extraer(run):
    d = ROOT / f"data/outputs/activo/ondas_N79_profunda_{run}_zfull"
    pasos, pos, vz = [], [], []
    sel = None
    for i, (paso, df) in enumerate(cuadros(d / "traj.lammpstrj")):
        if sel is None:
            bola = df.id > ID_MAX_LOSA
            cx, cy = df.loc[bola, "x"].mean(), df.loc[bola, "y"].mean()
            z = df.loc[~bola, "z"].to_numpy()
            ztop = float(np.median(z[z > z.max() - 0.4]))
            m = bola | ((df.y - cy).abs() < ESPESOR / 2)
            sel = np.where(m)[0]
            ids = df.id.to_numpy()[sel]
            tipo = np.where(ids > ID_MAX_LOSA, 2, 1)
        assert np.array_equal(df.id.to_numpy()[sel], ids)
        pasos.append(paso)
        pos.append(df[["x", "y", "z"]].to_numpy()[sel].astype(np.float32))
        vz.append(df.vz.to_numpy()[sel].astype(np.float32))
        if i % 20 == 0:
            print(run, i, paso, len(sel), flush=True)
    np.savez(d / "corte_y.npz", pasos=np.array(pasos), ids=ids, tipo=tipo, pos=np.stack(pos),
             vz=np.stack(vz), cx=cx, cy=cy, ztop=ztop)
    print("guardado", d / "corte_y.npz", np.stack(pos).shape)


if __name__ == "__main__":
    for r in sys.argv[1:]:
        extraer(r)
