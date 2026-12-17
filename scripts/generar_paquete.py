#!/usr/bin/env python3
"""F1 de la línea B (plan 2026-12-16): estado inicial de un modo superficial plano.

Lee la losa periódica relajada (lammps/in.paquete_relax), calcula la base de modos de la losa
(001) con 5 capas fijas (vecinos() y matrices() de analizar_energia_modos.py, la misma base de K2)
para k = (2πn/L)·d̂, d̂ = [100] o [110], elige el modo de Rayleigh (máximo peso |e_z|² en la capa
superior) y escribe posiciones u = Re(a e_l e^{ik·R}) y velocidades v = Re(−iω a e_l e^{ik·R})
(onda viajera hacia +k). La amplitud se fija por la deformación superficial ε = k·a·|e_0z|
(= v_z,sup/c, la misma definición que A/c_R de amplitud_onda_lineaB.py).

Uso: python3 scripts/generar_paquete.py relax.data salida.data --dir 110 --n 2 --eps 0.012
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analizar_energia_modos as K  # noqa: E402

H = K.H


def leer_data(path):
    lines = Path(path).read_text().splitlines()
    box = {}
    for ln in lines[:30]:
        p = ln.split()
        if len(p) >= 4 and p[2] in ("xlo", "ylo", "zlo"):
            box[p[2][0]] = (float(p[0]), float(p[1]))
    i = next(j for j, ln in enumerate(lines) if ln.strip().startswith("Atoms"))
    rows = []
    for ln in lines[i + 2:]:
        if not ln.strip():
            if rows:
                break
            continue
        rows.append(ln.split())
    a = np.array(rows, float)
    o = np.argsort(a[:, 0])
    return a[o], box, lines


def capas(z):
    ztop = z.max()
    l = np.rint((ztop - z) / H).astype(int)
    assert l.max() == K.NL - 1, (l.max(), K.NL)
    return l


def modo(kv):
    w2, e = np.linalg.eigh(K.matrices(kv[None, :], K.vecinos()))
    w2, e = w2[0], e[0]
    ez0 = np.abs(e[2, :]) ** 2                       # capa 0, componente z
    j = int(np.argmax(ez0))
    return float(np.sqrt(max(w2[j], 0))), e[:, j], j, w2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("relax")
    ap.add_argument("salida")
    ap.add_argument("--dir", choices=["100", "110"], required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--eps", type=float, required=True)
    a_ = ap.parse_args()

    at, box, _ = leer_data(a_.relax)
    Lx = box["x"][1] - box["x"][0]
    Ly = box["y"][1] - box["y"][0]
    assert abs(Lx - Ly) < 1e-9
    d = np.array([1.0, 0.0]) if a_.dir == "100" else np.array([1.0, 1.0])
    kv = 2 * np.pi * a_.n / Lx * d
    kmod = float(np.linalg.norm(kv))
    w, e, j, w2 = modo(kv)
    e = e.reshape(K.NMOV, 3)
    ph0 = np.angle(e[0, 2])
    e = e * np.exp(-1j * ph0)                        # u_z de la superficie real en fase 0
    ez0 = abs(e[0, 2])
    amp = a_.eps / (kmod * ez0)
    prof = np.arange(K.NMOV) * H
    frac_sup = float((np.abs(e[prof < np.pi / kmod]) ** 2).sum())

    ids, x, y, z = at[:, 0].astype(int), at[:, 2], at[:, 3], at[:, 4]
    l = capas(z)
    mov = l < K.NMOV
    fase = np.exp(1j * (kv[0] * x + kv[1] * y))
    U = np.zeros((len(at), 3))
    V = np.zeros((len(at), 3))
    el = e[np.minimum(l, K.NMOV - 1)]
    U[mov] = np.real(amp * el[mov] * fase[mov, None])
    V[mov] = np.real(-1j * w * amp * el[mov] * fase[mov, None])
    pos = np.c_[x, y, z] + U

    nat = len(at)
    with open(a_.salida, "w") as f:
        f.write(f"F1 paquete dir={a_.dir} n={a_.n} eps={a_.eps}\n\n{nat} atoms\n1 atom types\n\n")
        for c in "xyz":
            f.write(f"{box[c][0]:.12g} {box[c][1]:.12g} {c}lo {c}hi\n")
        f.write("\nMasses\n\n1 1\n\nAtoms # atomic\n\n")
        for i in range(nat):
            f.write(f"{ids[i]} 1 {pos[i,0]:.12g} {pos[i,1]:.12g} {pos[i,2]:.12g}\n")
        f.write("\nVelocities\n\n")
        for i in range(nat):
            f.write(f"{ids[i]} {V[i,0]:.12g} {V[i,1]:.12g} {V[i,2]:.12g}\n")
    meta = dict(dir=a_.dir, n=a_.n, eps=a_.eps, k=kv.tolist(), kmod=kmod, omega=w, c=w / kmod,
                indice_modo=j, ez0=float(ez0), amp=float(amp), frac_sup=frac_sup,
                vz_sup=float(w * amp * ez0), E_modo=float(0.5 * w**2 * amp**2 * mov.sum() / K.NMOV),
                KE_inicial=float(0.5 * (V**2).sum()), n_atomos=int(nat), n_moviles=int(mov.sum()),
                L=Lx, e=np.c_[e.real, e.imag].tolist())
    Path(a_.salida).with_suffix(".json").write_text(json.dumps(meta, indent=1))
    print(f"dir={a_.dir} n={a_.n} |k|={kmod:.4f} ω={w:.4f} c=ω/k={w/kmod:.3f} modo#{j} "
          f"|e0z|={ez0:.4f} frac(prof<λ/2)={frac_sup:.3f} a={amp:.4g} vz_sup={w*amp*ez0:.4g} "
          f"E_modo={meta['E_modo']:.4g} KE0={meta['KE_inicial']:.4g}")


if __name__ == "__main__":
    main()
