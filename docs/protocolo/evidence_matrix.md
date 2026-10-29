# Matriz viva de evidencia

Se actualiza al cerrar cada etapa. La foto fechada de partida es
`docs/auditoria/2026-10-15_matriz_resultados.md` (ID «A-n» = fila n de esa matriz).
Un cambio de estado exige: el informe de la etapa, la revisión adversarial y una
entrada en `decisions.md`.

Estados: CONFIRMADO · PROVISIONAL · INFERIDO · EXPLORATORIO · NO VERIFICABLE ·
NO DEMOSTRADO · CONTRADICCIÓN PENDIENTE. «Rev.» = revisión adversarial
(✓ hecha, ⧗ pendiente).

| ID | Afirmación | Evidencia (archivo) | Estado | Rev. | Próximo paso |
|---|---|---|---|---|---|
| E-01 (A-1) | Conservación de etotal + M g Z_cm en las 7 corridas profundas | auditoría §6.2 | CONFIRMADO | ⧗ | — |
| E-02 (A-2) | τ_th(7 v) y b = 0.275 ± 0.037 (primer cruce) se reproducen | auditoría §8.1; P1 §4 | CONFIRMADO como número | ⧗ | Confirmar los scripts en git |
| E-03 (A-4) | b > 0 es una firma de anarmonicidad (H1) | P1 §4–6 | **NO DEMOSTRADO**; b′ ≈ 0 tras normalizar por τ_c | ✓ | P2; experimento de §6 de P1 (autorización) |
| E-04 (nuevo) | F_rec = M dVcmz/dt + M g es la fuerza de contacto promediada en 0.2 τ | P1 §1, §3 | CONFIRMADO (derivación + impulso; el control de caída libre no prueba M); DESVIACIÓN de D-003 1(b) | ✓ | Aprobación del investigador |
| E-05 (nuevo) | τ_c = τ_eff(F) ∝ ε^(−0.239 ± 0.009), insensible a la ventana | P1 §2 | CONFIRMADO | ✓ | — |
| E-06 (nuevo) | b′ (τ_th/τ_c) compatible con 0; IC95 superior +0.11 a +0.35 | P1 §4 | PROVISIONAL (7 puntos, sin réplicas, τ_c y ε colineales; solo el primer cruce acota, IC95 sup. +0.11–0.13) | ✓ | Revisión estadística |
| E-07 (nuevo) | Con ξ_int, el instante de caída t* ∝ τ_c (escalón). No es específico de τ_c (v^−0.48 da lo mismo); el coeficiente ≈1 depende de definiciones | P1 §5, §10 | EXPLORATORIO, debilitado | ✓ | P2: pulso sintético a través del anillo |
| E-08 (nuevo) | La forma de la fuente es autosemejante para v ≥ 1.14, pero no a baja v (h10, h17 con cola) | P1 §2 | CONFIRMADO (cálculo); causa no determinada | ✓ | Inspección de la bola en h10/h17 |
| E-09 (A-5) | ξ es una longitud de coherencia | auditoría §7.1 | NO VALIDADO | — | P2 |
| E-10 (A-7) | El frente de energía es balístico | auditoría §9 | CONFIRMADO (definido por umbral) | — | P3: sensibilidad al umbral |
| E-11 (A-8, A-9) | Onda de Rayleigh; c_L = 8.28 | auditoría §6.4 | NO DEMOSTRADO / NO VERIFICABLE | — | P3 (cálculo elástico, autorización) |
| E-12 (A-10) | Eco de fondo a 10.5–14.0 τ | auditoría §9 | Artefacto del estimador | — | P3 |
| E-13 (A-12) | Termalización de la superficie | — | NO DEMOSTRADO | — | P4 |
| E-14 (A-15) | Instalación y ejecución reproducibles | auditoría §10 | Falso hoy | — | P6 |
| E-15 (A-16) | Novedad científica | — | PENDIENTE | — | P5 |

---

## Actualización P2 — 2026-10-15 (D-008)

La tabla anterior se conserva como estaba. **Para las filas listadas aquí, manda esta
sección.** Evidencia: `docs/auditoria/2026-10-15_p2_validacion_observables.md`.

| ID | Afirmación | Estado antes de P2 | **Estado tras P2** | Rev. | Próximo paso |
|---|---|---|---|---|---|
| E-03 | b > 0 es una firma de anarmonicidad (H1) | NO DEMOSTRADO | **NO DEMOSTRADO**: además, un pulso sin decoherencia produce b > 0 (P2 §3.7) | ✓ | — |
| E-06 | b′ compatible con 0 | PROVISIONAL | **NO CONCLUYENTE frente a la definición**: con el primer cruce, b′ = +0.04 … +0.09 en todas las variantes (≤ 1.9σ tras Birge); la definición de la edad lo mueve entre −0.03 y +0.09. La cota de P1 es demasiado estrecha (P2 §5.2, §6.2) | ✓ | Bootstrap pareado entre variantes |
| E-07 | Escalón t* ∝ τ_c | EXPLORATORIO, debilitado | **EXPLORATORIO, debilitado más**: el nivel de ξ_int lo pone el modo axisimétrico; la caída coincide aproximadamente con la salida de la energía del anillo (P2 §5.3) | ✓ | P2.1 (nulo de dilución) |
| E-09 | ξ es una longitud de coherencia | NO VALIDADO | **RETIRADO como interpretación**: ξ₁ mide la escala de C_amp solo en campos de media cero sin componente incoherente; confunde escala y fracción coherente; ξ_int no es una escala estable (P2 §3, §8) | ✓ | Reformular (D-008.4) |
| E-10 | Frente de energía balístico | CONFIRMADO (umbral) | **APROXIMADAMENTE LINEAL en la ventana, dependiente del umbral**: sin velocidad común; la tendencia con v solo aparece con u ≤ 0.15; acelera en 3/7 corridas (P2 §6) | ✓ | P3 |
| E-13 | Termalización de la superficie | NO DEMOSTRADO | **NO DEMOSTRADO**: τ_th deja de interpretarse como tiempo de termalización (D-008.4) | ✓ | Observables de redistribución (P4) |
| E-16 (nuevo) | La docstring de producción «ξ ~ λ/2» es correcta | — | **FALSO**: ξ₁ ≈ 0.29λ (P2 §3.5) | ✓ | Corregir con autorización (D-008.3) |
| E-17 (nuevo) | El primer cruce trata bien las estructuras > dmax | — | **FALSO**: da NaN y el ajuste lo descarta (censura por la derecha) (P2 §3.7) | ✓ | — |
| E-18 (nuevo) | El campo tras el pulso es ruido (piso de ξ₁ = «calor») | Supuesto del diseño | **FALSO**: C ≈ −0.3/−0.4 en d ≈ 2σ, \|z\| ≥ 20 frente al ruido blanco, en las 7 corridas (P2 §7, O1). Su naturaleza (ondas residuales, modos de red, …) **no está identificada** | ✓ | Caracterizar (P2.1/P4) |


## Actualización P1 malla — 2026-10-29 (D-009)

Para las filas listadas aquí manda esta sección. Evidencia: `resultados/superficie/malla_b_prima.log`.

| ID | Afirmación | Estado antes | **Estado tras la malla** | Rev. | Próximo paso |
|---|---|---|---|---|---|
| E-06 | b′ compatible con 0 | NO CONCLUYENTE frente a la definición | **NO DETERMINADO**: rango [−0.05, +0.16]; 2 de 60 celdas con z ≥ 3 (primer cruce, u = 0.20); integral ≤ 1.2σ | ✓ (revisor, 10-29) | P3/Lamb o parejas (N, v) |
| E-03 | b > 0 es firma de anarmonicidad (H1) | NO DEMOSTRADO | **NO DEMOSTRADO**: b′ máx. 0.156 < b ≈ 0.27; un residuo positivo no se descarta | ✓ | idem |
| E-19 (nuevo) | La duración de la fuente explica el acortamiento de τ_th | — | **PROVISIONAL**: b_c = 0.21–0.26 con cualquier medida de envolvente; b′ ≤ 0.16 en las 60 celdas | ✓ | idem |


## Actualización P3 — 2026-10-29 (D-010)

Evidencia: `resultados/superficie/p3_constantes_elasticas.log`.

| ID | Afirmación | Estado antes | **Estado tras P3** | Rev. | Próximo paso |
|---|---|---|---|---|---|
| E-11 (A-9) | c_L = 8.28 σ/τ | NO VERIFICABLE | **NO VERIFICADO**: el cristal da c_L[100] = 9.534 (−13 %) | ✗ | Revisar ventanas de eco que usan 8.28 |
| E-11 (A-8) | Onda de Rayleigh | NO DEMOSTRADO | **NO DEMOSTRADO, ahora acotado**: c_R = 5.258; el frente medido está entre 0.9 y 1.18 c_R y crece con v | ✗ | Surrogate lineal forzado con F_rec |
| E-20 (nuevo) | Ventana limpia del eco vertical = 13.85 τ | PROVISIONAL | **PROBABLEMENTE SOBRESTIMADA**: con c_L = 9.534 la ida y vuelta es 12.0 τ | ✗ | Contar puntos de ajuste con t > 12 τ |


## Actualización eco vertical — 2026-10-29 (D-011)

| ID | Afirmación | Estado antes | **Estado tras la comprobación** | Rev. | Próximo paso |
|---|---|---|---|---|---|
| E-20 | Ventana limpia del eco vertical = 13.85 τ | PROBABLEMENTE SOBRESTIMADA | **SOBRESTIMADA (12.0 τ con c_L = 9.534), pero NO CONDICIONA los ajustes**: todos los puntos tienen t ≤ 9.05 τ por la saturación lateral | ✗ | Corregir 8.28 en los scripts |
| E-21 (nuevo) | El pico de KE baja a la velocidad longitudinal lineal | — | **NO**: 5.4–7.2 σ/τ (mediana 6.5), distinta de 9.534 y de 8.28; causa no identificada | ✗ | Descomponer KE por polarización (vz frente a vx, vy) en el plano de fondo |
