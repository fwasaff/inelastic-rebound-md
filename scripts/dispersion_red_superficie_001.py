#!/usr/bin/env python3
"""Dinámica de red armónica de la losa fcc (001) LJ, para contrastar las crestas de K1 (D-018).

Losa como la de las corridas profundas: a0 = 1.5496, LJ ε = σ = 1, rc = 2.5, Nl capas (2 átomos
por capa en la celda convencional a0 × a0, periódica en x, y), las 2 capas del fondo fijas,
superficie superior sin relajar. Para k a lo largo de [100] o [110] diagonaliza la matriz dinámica
y da:
  * la frecuencia del modo con más peso de u_z en la capa superior (lo que mira la cresta de P_z);
  * la de volumen c_T, c_L a k pequeño (comprobación de las constantes elásticas de D-010).

Uso: python3 scripts/dispersion_red_superficie_001.py [Nl]
"""
import sys
import numpy as np

A0 = 1.5496
RC = 2.5
NL = int(sys.argv[1]) if len(sys.argv) > 1 else 80
NFIX = 2


def dphi(r):
    return -48 / r**13 + 24 / r**7


def d2phi(r):
    return 624 / r**14 - 168 / r**8


def resorte(d):
    r = np.linalg.norm(d)
    u = d / r
    return d2phi(r) * np.outer(u, u) + dphi(r) / r * (np.eye(3) - np.outer(u, u))


def losa(nl):
    pos = []
    for l in range(nl):
        z = (nl - 1 - l) * A0 / 2          # capa 0 = superior
        if l % 2 == 0:
            pos += [(0, 0, z), (A0 / 2, A0 / 2, z)]
        else:
            pos += [(A0 / 2, 0, z), (0, A0 / 2, z)]
    return np.array(pos, float)


def pares(pos):
    out = []
    n = len(pos)
    for i in range(n):
        for j in range(n):
            for sx in range(-2, 3):
                for sy in range(-2, 3):
                    R = np.array([sx * A0, sy * A0, 0.0])
                    d = pos[j] + R - pos[i]
                    r = np.linalg.norm(d)
                    if 1e-9 < r < RC:
                        out.append((i, j, d, resorte(d)))
    return out


def matriz(k, pares_, n, libres):
    D = np.zeros((n, 3, n, 3), complex)
    for i, j, d, K in pares_:
        D[i, :, i, :] += K
        D[i, :, j, :] -= K * np.exp(1j * (k @ d))
    idx = np.array([3 * a + c for a in libres for c in range(3)])
    D = D.reshape(3 * n, 3 * n)[np.ix_(idx, idx)]
    return 0.5 * (D + D.conj().T)


def bulk(k):
    """Matriz dinámica del fcc infinito (1 átomo) a vector k."""
    D = np.zeros((3, 3), complex)
    rng = range(-3, 4)
    base = [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]
    for a in rng:
        for b in rng:
            for c in rng:
                for bx in base:
                    d = A0 * (np.array([a, b, c]) + np.array(bx))
                    r = np.linalg.norm(d)
                    if 1e-9 < r < RC:
                        K = resorte(d)
                        D += K * (1 - np.exp(1j * (k @ d)))
    return np.linalg.eigvalsh(0.5 * (D + D.conj().T))


def main():
    print(f"Losa fcc (001) LJ rc = {RC}, a0 = {A0}, {NL} capas ({NFIX} fijas), sin relajar")
    kk = 0.02
    for nom, kh in (("[100]", np.array([1, 0, 0.])), ("[110]", np.array([1, 1, 0.]) / np.sqrt(2))):
        w = np.sqrt(np.abs(bulk(kk * kh)))
        print(f"volumen {nom} k = {kk}: velocidades {np.round(w / kk, 3)}")
    pos = losa(NL)
    pr = pares(pos)
    n = len(pos)
    libres = [a for a in range(n) if a < 2 * (NL - NFIX)]
    top = [libres.index(a) for a in (0, 1)]
    for nom, kh in (("[100]", np.array([1, 0, 0.])), ("[110]", np.array([1, 1, 0.]) / np.sqrt(2))):
        print(f"\n{nom}: k, ω(modo con más u_z en la capa 0, ω < 8), c = ω/k, peso u_z capa 0, "
              f"ω_min (modo más bajo), c_min")
        for k in (0.10, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
            w2, V = np.linalg.eigh(matriz(k * kh, pr, n, libres))
            V = V.reshape(len(libres), 3, -1)
            peso = np.sum(np.abs(V[top, 2, :]) ** 2, axis=0)
            w = np.sqrt(np.clip(w2, 0, None))
            j = int(np.argmax(np.where(w < 8, peso, -1)))
            print(f"  {k:.2f}  {w[j]:.4f}  {w[j]/k:.3f}  {peso[j]:.4f}   {w[0]:.4f}  {w[0]/k:.3f}")


if __name__ == "__main__":
    main()
