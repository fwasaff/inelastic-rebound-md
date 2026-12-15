#!/usr/bin/env python3
"""Exploratorio (no declarado): por qué la cresta de K1 en [100] va bajo c_R. Ventanas en t y en x,y.
Comparar con dinámica de red: scripts/dispersion_red_superficie_001.py (ajuste por el origen 5.105 [100], 5.745 [110])."""
import sys, numpy as np
sys.path.insert(0,str(__import__('pathlib').Path(__file__).parent)); sys.argv=['x']
import analizar_kw_superficie as a
for run in ['h10','h28.15','h56.93','h140']:
    d=np.load(a.ruta(run)/'kw_capas.npz'); f=np.load(a.ruta(run)/'fig_coherencia_frente_estela.npz')
    t=d['pasos']*0.005; ti=float(f['t_imp'])
    m0=d['capa']==0; xy=d['xy'][m0]
    lejos=np.all((xy>20)&(xy<a.L-20),axis=1)
    casos=[('todo',np.ones(len(t),bool),np.ones(len(xy),bool)),
           ('A: t<t_imp+10',t<ti+10,np.ones(len(xy),bool)),
           ('B: sin bordes 20σ',np.ones(len(t),bool),lejos),
           ('D: t>t_imp+8',t>ti+8,np.ones(len(xy),bool)),
           ('C: solo borde y<12',np.ones(len(t),bool),(xy[:,1]<12)|(xy[:,1]>a.L-12))]
    for lab,st,sx in casos:
        out=[]
        for dirc in ('100','110'):
            km,V=a.transformada(xy[sx],d['v'][st][:,m0][:,sx],dirc)
            wp,P,*_=a.espectro(V); ks,wc,_,_=a.cresta(km,wp,P[...,2]); c,se=a.ajuste_c(ks,wc)
            out.append(f"[{dirc}] c={c:.3f}±{se:.3f}")
        print(f"{run:7s} {lab:20s} ({st.sum()} cuadros, {sx.sum()} átomos)  "+'  '.join(out), flush=True)
