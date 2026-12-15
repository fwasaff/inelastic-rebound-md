"""
planitud_contacto.py — predictor geométrico de la cara de contacto (D-017).

n_c(r) = número de átomos de la bola (rotada con ax, ay, az extrínsecos x→y→z, igual que
displace_atoms en in.bounce_cluster) a menos de r de su átomo más bajo en z.
Predictor principal: n_c(1.0σ); secundario: n_c(0.6σ). Fijado en D-016 (exploratorio) y
declarado en docs/protocolo/2026-12-15_D017_declaracion_previa.md antes de correr.

Uso: python3 scripts/planitud_contacto.py ORIENTACIONES.txt [cluster.dat]
"""
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation as R

ROOT = Path(__file__).resolve().parents[1]


def leer_cluster(path):
    txt = Path(path).read_text().split("Atoms")[1].split("Velocities")[0].strip().splitlines()
    X = np.array([[float(v) for v in l.split()[2:5]] for l in txt[1:] if l.strip()])
    return X - X.mean(0)


def n_c(X, ang, r):
    z = R.from_euler("xyz", ang, degrees=True).apply(X)[:, 2]
    return int((z < z.min() + r).sum())


if __name__ == "__main__":
    X = leer_cluster(sys.argv[2] if len(sys.argv) > 2 else ROOT / "lammps/clusters/cluster_N79_min.dat")
    for k, ax, ay, az in np.loadtxt(sys.argv[1]):
        print(f"{int(k):02d} {n_c(X, [ax, ay, az], 1.0):3d} {n_c(X, [ax, ay, az], 0.6):3d}")
