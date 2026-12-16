"""
render_lineaB_ovito.py — Animaciones OVITO de la línea B (onda o calor) en las losas profundas.

Dos vistas, coloreadas por la velocidad vertical v_z con un mapa divergente (azul: baja, rojo:
sube, blanco: quieto). Con v_z con signo, una onda coherente se ve como bandas anchas y suaves
que alternan de signo; el calor se vería como un moteado átomo a átomo. La energía cinética no
distingue una cosa de la otra.

  --vista cenital : la capa superior vista desde arriba (caché kw_capas.npz de K1). La onda de
                    Rayleigh sale como un anillo anisótropo. La curva negra marca dónde estaría su
                    frente si viajara a la velocidad de fase de Rayleigh de la red, c_R(θ)·Δt
                    (dinámica de red, dispersion_red_superficie_001.log, reescalada a los k de
                    K1). Se ve si el frente la adelanta (E2: a v alta, +6–9 %) y cuándo llega a
                    los bordes libres y se refleja.
  --vista corte   : lámina vertical de 3 σ por el punto de impacto (corte_y.npz, de
                    scripts/extraer_corte_lineaB.py). Arcos: c_L·Δt (azul) y c_T·Δt (naranja)
                    desde el punto de impacto; marcas verdes en la superficie: c_R·Δt en [100].

Δt = t − t_pico, con t_pico el máximo de U_c (bounce.dat). La escala de color se fija por corrida
(percentil 99.5 de |v_z| en t − t_pico ≈ 6 τ): se comparan formas entre velocidades; la amplitud
absoluta va en la barra de color.

Uso (desde la raíz del repositorio):
    LD_LIBRARY_PATH=~/ovito_env/lib/python3.12/site-packages/PySide6/Qt/lib \\
    nice -n 15 ~/ovito_env/bin/python scripts/render_lineaB_ovito.py --run h140 --vista cenital
Salida: docs/reuniones/gonzalo/videos_reunion/03_lineaB_onda_calor_2026-12/{vista}_{run}.mp4
        (+ un cuadro fijo en cuadros/{vista}_{run}.png)
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import tempfile

import numpy as np
from ovito.data import DataCollection
from ovito.pipeline import Pipeline, StaticSource
from ovito.vis import (OpenGLRenderer, ParticlesVis, PythonViewportOverlay, Viewport,
                       ViewportOverlayInterface)

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
L, DT = 123.97, 0.005
CL, CT = 9.534, 7.194                 # [100] y [001] (cúbico), D-010
CR_RED_100 = 5.105                    # Rayleigh de la red en [100] (ajuste en los k de K1)
VEL = {"h10": 0.55, "h17": 0.82, "h28.15": 1.12, "h56.93": 1.66, "h79.03": 1.97,
       "h109": 2.34, "h140": 2.66}

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--vista", choices=["cenital", "corte"], required=True)
p.add_argument("--out", default=None)
p.add_argument("--fps", type=int, default=8)
p.add_argument("--frames", type=int, default=0, help="0 = todos")
args = p.parse_args()

RUN = os.path.join(RAIZ, f"data/outputs/activo/ondas_N79_profunda_{args.run}_zfull")
OUT = args.out or os.path.join(RAIZ, "docs/reuniones/gonzalo/videos_reunion/03_lineaB_onda_calor_2026-12",
                                f"{args.vista}_{args.run}.mp4")
TMP = tempfile.mkdtemp(prefix=f"lineaB_{args.vista}_{args.run}_", dir="/tmp/claude-1000")

bd = np.loadtxt(os.path.join(RUN, "bounce.dat"), comments="#")
t_pico = float(bd[np.argmax(bd[:, 6]), 0])

txt = open(os.path.join(RAIZ, "resultados/superficie/dispersion_red_superficie_001.log")).read()
ang = np.array([(float(a), float(c)) for a, c in
                re.findall(r"θ=\s*(\d+)°\s+SAW con más u_z: c=([\d.]+)", txt)])
TH, CTH = np.radians(ang[:, 0]), ang[:, 1] * CR_RED_100 / ang[0, 1]


def c_rayleigh(phi):
    f = np.mod(phi, np.pi / 2)
    return np.interp(np.minimum(f, np.pi / 2 - f), TH, CTH)


# --- datos -----------------------------------------------------------------------------------
corte_npz = os.path.join(RUN, "corte_y.npz")
if args.vista == "cenital":
    d = np.load(os.path.join(RUN, "kw_capas.npz"))
    m = d["capa"] == 0
    xy, V = d["xy"][m], d["v"][:, m, 2]
    ztop = float(d["ztop"])
    pasos = d["pasos"]
    POS = np.c_[xy, np.full(len(xy), ztop)][None].repeat(len(pasos), 0)
    TIPO = np.ones(len(xy), int)
    if os.path.exists(corte_npz):
        c = np.load(corte_npz)
        cx, cy = float(c["cx"]), float(c["cy"])
    else:
        cx, cy = xy[:, 0].mean(), xy[:, 1].mean()
    radio, size = 0.62, (1000, 1000)
else:
    c = np.load(corte_npz)
    POS, V, TIPO, pasos = c["pos"], c["vz"], c["tipo"], c["pasos"]
    cx, cy, ztop = float(c["cx"]), float(c["cy"]), float(c["ztop"])
    radio, size = 0.52, (1400, 840)
t = pasos * DT - t_pico
nfr = len(pasos) if args.frames == 0 else min(args.frames, len(pasos))
k6 = int(np.argmax(t >= 6.0))
vmax = float(np.percentile(np.abs(V[k6][TIPO == 1]), 99.5))
print(f"{args.run} {args.vista}: {POS.shape[1]} átomos, {len(pasos)} cuadros, t_pico = {t_pico:.2f}, "
      f"escala ±{vmax:.4f}", flush=True)

FONDO = (0.78, 0.78, 0.78)          # gris: la losa quieta (blanca) se distingue del vacío
AZUL, BLANCO, ROJO = np.array([0.13, 0.40, 0.67]), np.ones(3), np.array([0.70, 0.09, 0.17])


def colores(vz, tipo):
    s = np.clip(vz / vmax, -1, 1)[:, None]
    col = np.where(s < 0, BLANCO + (AZUL - BLANCO) * (-s), BLANCO + (ROJO - BLANCO) * s)
    col[tipo == 2] = (0.90, 0.62, 0.0)
    return col


def coleccion(k):
    dc = DataCollection()
    cell = dc.create_cell([[L, 0, 0, 0], [0, L, 0, 0], [0, 0, 90, 0]], pbc=(False, False, False))
    cell.vis.enabled = False
    pa = dc.create_particles(count=POS.shape[1])
    pa.create_property("Position", data=POS[k].astype(float))
    pa.create_property("Color", data=colores(V[k], TIPO))
    pa.create_property("Radius", data=np.full(POS.shape[1], radio))
    pa.vis.shape = ParticlesVis.Shape.Circle          # sombreado plano: el color es el dato
    return dc


# un pipeline nuevo por cuadro: reasignar StaticSource.data no invalida la caché del pipeline
pipe = Pipeline(source=StaticSource(data=coleccion(0)))
pipe.add_to_scene()

if args.vista == "cenital":
    vp = Viewport(type=Viewport.Type.Top, camera_pos=(L / 2, L / 2, ztop + 50), fov=L / 2 * 1.06)
else:
    vp = Viewport(type=Viewport.Type.Front, camera_pos=(L / 2, cy, ztop / 2 + 7), fov=ztop / 2 + 14)


class Anotaciones(ViewportOverlayInterface):
    dt = 0.0

    def render(self, canvas, *, data, pipeline, interactive, frame, **kw):
        from ovito.qt_compat import QtCore, QtGui
        W, H = canvas.logical_size
        dt = self.dt

        def px(x, y, z):
            q = canvas.project_location((x, y, z))
            return None if q is None else QtCore.QPointF(q[0] * W, (1 - q[1]) * H)

        def pluma(rgb, ancho, estilo=QtCore.Qt.PenStyle.SolidLine):
            pen = QtGui.QPen(QtGui.QColor(*rgb))
            pen.setWidthF(ancho)
            pen.setStyle(estilo)
            return pen

        with canvas.qt_painter() as pt:
            pt.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
            if dt > 0:
                if args.vista == "cenital":
                    phi = np.linspace(0, 2 * np.pi, 361)
                    r = c_rayleigh(phi) * dt
                    pts = [px(cx + ri * np.cos(f), cy + ri * np.sin(f), ztop + 1) for f, ri in zip(phi, r)]
                    pt.setPen(pluma((0, 0, 0, 230), 2.2))
                    pt.drawPolyline(QtGui.QPolygonF([q for q in pts if q is not None]))
                else:
                    for cc, rgb in ((CL, (0, 114, 178, 235)), (CT, (213, 94, 0, 235))):
                        a = np.linspace(np.pi, 2 * np.pi, 241)
                        zz = ztop + cc * dt * np.sin(a)
                        pts = [px(cx + cc * dt * np.cos(ai), cy + 5, z) for ai, z in zip(a, zz) if z > 0]
                        pt.setPen(pluma(rgb, 2.4, QtCore.Qt.PenStyle.DashLine))
                        if len(pts) > 1:
                            pt.drawPolyline(QtGui.QPolygonF(pts))
                    pt.setPen(pluma((0, 158, 115, 255), 4.0))
                    for s in (-1, 1):
                        x = cx + s * CR_RED_100 * dt
                        if 0 < x < L:
                            pt.drawLine(px(x, cy + 5, ztop + 1.2), px(x, cy + 5, ztop + 5.0))
            # barra de color (solo geometría con QPainter)
            x0, y0, bw, bh = W * 0.62, H * 0.955, W * 0.30, H * 0.022
            g = QtGui.QLinearGradient(x0, 0, x0 + bw, 0)
            g.setColorAt(0.0, QtGui.QColor.fromRgbF(*AZUL))
            g.setColorAt(0.5, QtGui.QColor.fromRgbF(1, 1, 1))
            g.setColorAt(1.0, QtGui.QColor.fromRgbF(*ROJO))
            pt.fillRect(QtCore.QRectF(x0, y0 - bh, bw, bh), g)
            pt.setPen(QtGui.QColor(60, 60, 60))
            pt.drawRect(QtCore.QRectF(x0, y0 - bh, bw, bh))
        # textos (con el motor de texto de OVITO; QPainter no tiene fuentes sin QGuiApplication)
        tinta = (0.08, 0.08, 0.08)
        canvas.draw_text(f"{args.run}&nbsp;&nbsp;&nbsp;v = {VEL.get(args.run, 0):.2f} σ/τ&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;t − t<sub>pico</sub> = {dt:+5.2f} τ",
                         (0.015, 0.985), font_size=0.036, anchor="north west", color=tinta,
                         outline_width=2, outline_color=(1, 1, 1))
        nota = ("curva negra: frente de Rayleigh lineal de la red, c<sub>R</sub>(θ)·Δt"
                if args.vista == "cenital" else
                "azul: c<sub>L</sub>·Δt&nbsp;&nbsp;&nbsp;&nbsp;naranja: c<sub>T</sub>·Δt&nbsp;&nbsp;&nbsp;&nbsp;verde (superficie): c<sub>R</sub>·Δt")
        canvas.draw_text(nota, (0.015, 0.935), font_size=0.026, anchor="north west", color=tinta,
                         outline_width=2, outline_color=(1, 1, 1))
        for frac, lab in ((0, f"−{vmax:.3f}"), (0.5, "0"), (1, f"+{vmax:.3f}")):
            canvas.draw_text(lab, (0.62 + 0.30 * frac, 0.075), font_size=0.024, anchor="south",
                             color=tinta, outline_width=2, outline_color=(1, 1, 1))
        if args.vista == "cenital":
            # ejes cristalinos: x = [100], diagonal = [110]
            with canvas.qt_painter() as pt:
                from ovito.qt_compat import QtCore, QtGui
                pen = QtGui.QPen(QtGui.QColor(20, 20, 20))
                pen.setWidthF(2.2)
                pt.setPen(pen)
                ox, oy, lg = 0.05 * W, 0.93 * H, 0.07 * W
                pt.drawLine(QtCore.QPointF(ox, oy), QtCore.QPointF(ox + lg, oy))
                pt.drawLine(QtCore.QPointF(ox, oy), QtCore.QPointF(ox + lg * 0.72, oy - lg * 0.72))
            canvas.draw_text("[100]", (0.05 + 0.075, 0.07), font_size=0.024, anchor="west",
                             color=tinta, outline_width=2, outline_color=(1, 1, 1))
            canvas.draw_text("[110]", (0.05 + 0.053, 0.07 + 0.055), font_size=0.024, anchor="south west",
                             color=tinta, outline_width=2, outline_color=(1, 1, 1))
        canvas.draw_text("v<sub>z</sub> [σ/τ]", (0.60, 0.034), font_size=0.026, anchor="east",
                         color=tinta, outline_width=2, outline_color=(1, 1, 1))


anot = Anotaciones()
vp.overlays.append(PythonViewportOverlay(delegate=anot))
rend = OpenGLRenderer()

for k in range(nfr):
    pipe.remove_from_scene()
    pipe = Pipeline(source=StaticSource(data=coleccion(k)))
    pipe.add_to_scene()
    anot.dt = float(t[k])
    vp.render_image(filename=f"{TMP}/f{k:04d}.png", size=size, renderer=rend, background=FONDO)
    if k % 20 == 0:
        print(f"  cuadro {k}/{nfr}  t − t_pico = {t[k]:+.2f}", flush=True)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
subprocess.run(["ffmpeg", "-y", "-framerate", str(args.fps), "-pattern_type", "glob",
                "-i", f"{TMP}/*.png", "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2",
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", OUT],
               check=True, capture_output=True)
t_cuadro = 9.0 if args.vista == "cenital" else 4.5   # corte: antes del eco del fondo
kc = int(np.argmax(t >= t_cuadro)) if t[-1] >= t_cuadro else nfr - 1
os.makedirs(os.path.join(os.path.dirname(OUT), "cuadros"), exist_ok=True)
shutil.copy(f"{TMP}/f{min(kc, nfr - 1):04d}.png",
            os.path.join(os.path.dirname(OUT), "cuadros", os.path.basename(OUT).replace(".mp4", ".png")))
shutil.rmtree(TMP)
print(f"listo: {OUT} ({os.path.getsize(OUT) / 1e6:.1f} MB)")
