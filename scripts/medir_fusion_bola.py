"""
medir_fusion_bola.py — punto B.4 del plan (bitácora 2026-10-12), objeción 16.

¿La bola de N=79 sigue siendo un sólido tras el impacto? Mide, en los dumps
`ondas_N79_profunda_h*_zfull`, DOS cosas estructurales (más allá de T_eff, que es
un solo número de bounce.dat):

  S(t)  supervivencia de enlaces: de los pares de la bola con r < R_ENLACE (1.35 σ,
        entre 1er vecino 1.10 y 2º vecino 1.55 del FCC) en el PRIMER fotograma
        (FCC perfecto), ¿qué fracción sigue con r < R_ENLACE en el instante t?
        Sólido: ~1 (solo vibra). Fundido: los vecinos se intercambian y S cae.
  g(r)  distribución de pares de la bola en el último fotograma, vs el FCC inicial.

Lee solo las últimas 79 líneas de cada fotograma (la bola son los ids más altos,
1036841..1036919; se VERIFICA en cada fotograma que type==2 y id en rango): no
parsea el millón de átomos de superficie, por eso es rápido.

NO fija un umbral de fusión: reporta S y T_eff por altura para leer una DISCONTINUIDAD
respecto a las alturas sólidas de baja v, que sirven de calibración.

Uso:  python3 scripts/medir_fusion_bola.py [--alturas 10 17 28.15 ...]
"""
import argparse
import os
import sys
from itertools import islice
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from ajustar_tau_th_robusto import BASE

N_BOLA = 79
R_ENLACE = 1.35
DT = 0.005
RMAX, DR = 2.6, 0.03
OUT = "data/outputs/activo/fig_fusion_bola.png"


def leer_bola(traj):
    steps, xyz = [], []
    with open(traj) as f:
        while True:
            head = f.readline()
            if not head:
                break
            steps.append(int(f.readline()))
            f.readline()
            n = int(f.readline())
            for _ in range(5):
                f.readline()
            for _ in islice(f, n - N_BOLA):          # saltar la superficie sin parsear
                pass
            filas = [f.readline().split() for _ in range(N_BOLA)]
            a = np.array(filas, dtype=float)
            ids, typ = a[:, 0].astype(int), a[:, 1].astype(int)
            if not (np.all(typ == 2) and ids.min() == n - N_BOLA + 1 and ids.max() == n):
                raise RuntimeError(f"{traj}: las últimas {N_BOLA} líneas no son la bola")
            o = np.argsort(ids)
            xyz.append(a[o][:, 2:5])
    return np.array(steps) * DT, np.array(xyz)


def gr(xyz):
    n = len(xyz)
    d = np.concatenate([np.linalg.norm(xyz[i + 1:] - xyz[i], axis=1) for i in range(n - 1)])
    edges = np.arange(0, RMAX + DR, DR)
    h, _ = np.histogram(d, bins=edges)
    r = 0.5 * (edges[1:] + edges[:-1])
    g = h / (4 * np.pi * r ** 2 * DR + 1e-12)
    return r, g / np.max(g[r > 0.6])


def medir(h):
    D = BASE.format(h=h)
    t, xyz = leer_bola(f"{D}/traj.lammpstrj")
    b = np.loadtxt(f"{D}/bounce.dat", comments="#")
    tb_t, z, tb, uc = b[:, 0], b[:, 1], b[:, 4], b[:, 6]
    t_imp = tb_t[np.argmin(z)]
    idx = np.where(np.abs(uc) > 1e-9)[0]
    t_fin_contacto = tb_t[idx[-1]]
    v = float(np.max(np.abs(b[tb_t <= t_imp, 2])))

    def pares(x):
        return np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)

    D0 = pares(xyz[0])
    iu = np.triu_indices(N_BOLA, 1)
    enl0 = D0[iu] < R_ENLACE
    S = np.array([np.mean(pares(x)[iu][enl0] < R_ENLACE) for x in xyz])
    Teff = 2.0 * np.interp(t, tb_t, tb) / (3 * N_BOLA - 3)
    r, g0 = gr(xyz[0])
    _, g1 = gr(xyz[-1])
    return dict(h=h, v=v, t=t, t_imp=t_imp, t_fc=t_fin_contacto, S=S, Teff=Teff,
                r=r, g0=g0, g1=g1, nenl=int(enl0.sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alturas", nargs="+",
                    default=["10", "17", "28.15", "56.93", "79.03", "109", "140"])
    ap.add_argument("--procesos", type=int, default=4)
    a = ap.parse_args()
    with Pool(a.procesos) as p:
        R = p.map(medir, a.alturas)

    print("=" * 96)
    print(f"B.4 — estructura de la bola tras el impacto (enlaces: r < {R_ENLACE} σ, "
          f"{R[0]['nenl']} enlaces iniciales)")
    print("=" * 96)
    print(f"{'h0':>7} {'v':>6} | {'T_eff(fin)':>10} {'T_eff(max)':>10} | "
          f"{'S min':>6} {'S fin':>6} {'S medio':>8}   (S medio = fotogramas con t > fin contacto + 2 τ)")
    for r in R:
        post = r["t"] > r["t_fc"] + 2.0
        print(f"{r['h']:>7} {r['v']:6.3f} | {r['Teff'][-1]:10.3f} {r['Teff'].max():10.3f} | "
              f"{r['S'].min():6.3f} {r['S'][-1]:6.3f} {np.mean(r['S'][post]) if post.any() else np.nan:8.3f}")
    print("\n(Lectura: buscar una DISCONTINUIDAD en S respecto a las alturas de baja v,")
    print(" que son sólidas por T_eff << 0.3. No hay umbral fijado de antemano.)")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    cols = plt.cm.viridis(np.linspace(0, 0.9, len(R)))
    for r, c in zip(R, cols):
        ax[0].plot(r["t"] - r["t_imp"], r["S"], color=c, label=f"h0={r['h']} (v={r['v']:.2f})")
        ax[1].plot(r["v"], r["S"][-1], "o", color=c)
        ax[2].plot(r["r"], r["g1"] + 1.1 * R.index(r), color=c)
    ax[0].set(xlabel=r"$t-t_{imp}$ [$\tau$]", ylabel="S: enlaces iniciales que sobreviven",
              title="Supervivencia de enlaces"); ax[0].legend(fontsize=7)
    ax[1].set(xlabel="v_imp", ylabel="S en el último fotograma", title="S final vs v")
    ax[2].set(xlabel="r [σ]", ylabel="g(r) (desplazado)", title="g(r) final por altura")
    for x in (1.0954, 1.5496, 1.898, 2.19):
        ax[2].axvline(x, color="0.8", lw=0.8, zorder=0)
    fig.tight_layout(); fig.savefig(OUT, dpi=160)
    print(f"Figura: {OUT}")


if __name__ == "__main__":
    main()
