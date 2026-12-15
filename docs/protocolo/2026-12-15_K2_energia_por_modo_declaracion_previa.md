# Declaración previa — K2: energía por modo resuelta en el tiempo en las losas profundas (línea B)

**Escrita:** 2026-12-15, ANTES de escribir el código de análisis y sin haber proyectado ningún
cuadro sobre modos. Lo único mirado de los datos para escribirla es lo que fija la ventana:
primer y último cuadro del dump, e intervalo de contacto (Uc en `bounce.dat`). Post-proceso de
corridas existentes: **sin MD nueva** (D-004 no aplica). Pedido de Felipe (2026-12-15): «sí,
escribe la declaración de K2».

**Pregunta.** Una vez terminado el contacto, ¿la energía de la losa se reparte entre sus modos
normales (calor) o cada modo conserva la que recibió (onda lineal)? Y si se reparte, ¿lo hace más
rápido cuanto mayor es v, como pide H1?

**Por qué este observable.** En un cristal armónico, una vez que la fuente se apaga, la energía
de cada modo normal es constante: reflexiones en bordes, en el fondo o conversiones de modo no la
cambian, porque son lineales. **Todo reparto entre frecuencias posterior al contacto es
anarmonicidad**, que es el mecanismo de H1. Y queda fuera el confundidor que dejó b′ sin
determinar (P1, D-009): la fuente depende de v, pero después de t_c ya no actúa. La energía por
modo instantánea, E_λ = ½|Q̇_λ|² + ½ω_λ²|Q_λ|², se calcula con posiciones y velocidades de un solo
cuadro (Feng 2017, Larkin 2013, forma Φ con vectores propios). No necesita una FFT en el tiempo, de
modo que el muestreo de 0.25 τ, con Nyquist en 12.6 τ⁻¹ frente al máximo de la red de ≈ 27 τ⁻¹, no
la limita.

## Datos
Mismas corridas que K1 (D-018):
`data/outputs/activo/ondas_N79_profunda_h{10,17,28.15,56.93,79.03,109,140}_zfull/`.
- **Losa:** fcc 80×80×40 celdas (a₀ = 1.5496), 80 capas (001), las 2 del fondo fijas.
  `boundary s s f`, con bordes laterales libres. Minimizada y a T = 0 antes del impacto.
- **Bola:** N = 79, orientación canónica, c_ps = 0.
- **Dump:** cada 0.25 τ, 88 cuadros, columnas id type x y z vx vy vz ke pe. Se excluyen los
  79 átomos de la bola.

| corrida | v | dump (τ) | Uc > 0.01 ε (τ) |
|---|---|---|---|
| h10 | 0.554 | 23.25–45.00 | 22.3–28.6 |
| h17 | 0.819 | 32.50–54.25 | 32.2–38.3 |
| h28.15 | 1.118 | 43.25–65.00 | 43.6–49.3 |
| h56.93 | 1.656 | 63.25–85.00 | 64.1–68.6 |
| h79.03 | 1.973 | 75.25–97.00 | 76.3–80.3 |
| h109 | 2.335 | 89.00–110.75 | 90.1–93.6 |
| h140 | 2.657 | 101.25–123.00 | 102.5–105.8 |

**Fin del contacto:** t_c = último instante de `bounce.dat` con Uc > 0.01 ε. La tabla repulsiva
llega a 2.5 σ con una cola de 10⁻⁴ ε, así que «Uc > 0» no sirve como criterio.
**Ventana de análisis:** [t_c + 1 τ, último cuadro], unos 15 τ por corrida, unos 60 cuadros.

## Base de modos (fijada ahora)
- **Matriz dinámica armónica** de la losa (001) periódica en x, y. Mismo potencial que la MD
  (LJ, rc = 2.5), 80 capas, 2 fijas, red sin relajar. Celda primitiva 2D de un átomo por capa:
  3 × 78 = 234 grados de libertad por k∥. Es la construcción de
  `scripts/dispersion_red_superficie_001.py` con la celda primitiva en lugar de la convencional.
  Valida c_T y c_L de D-010.
- **Malla de k∥:** la que da la FFT 2D de cada capa sobre la rejilla de paso a₀/2, de M = 162
  puntos por lado, con ceros donde no hay átomo. Por la paridad de la red, los índices (p, q) y
  (p + 81, q + 81) son el mismo k∥. Se usa un representante de cada par: 13 122 vectores k∥.
- **Proyección:**
  - Desplazamiento: u_j(t) = r_j(t) − r_j(primer cuadro). La losa está minimizada y en reposo
    antes del contacto; el control K2c mide el error de esta referencia.
  - Por capa y componente: Ũ_ℓ(k) y Ṽ_ℓ(k), con normalización √2/M (Parseval sobre los k únicos).
  - Amplitudes de modo: Q_λ = e_λ† Ũ y Q̇_λ = e_λ† Ṽ, con m = 1.
  - Energía de cada modo: E_λ como arriba.
  - La fase de la FFT (posiciones reales) y la de la matriz dinámica (separaciones reales) usan la
    misma convención; el control K2a lo comprueba.
- **Frecuencia de corte ω_h:** la mediana de las 13 122 × 234 frecuencias de la base, calculada de
  la red, no de los datos. Con equipartición (calor a cualquier temperatura), la mitad de la
  energía queda por encima de ω_h.
- **Modo «superficial»:** más del 70 % de |e_λ|² en las capas con profundidad < π/|k∥| (media
  longitud de onda), solo para |k∥| ≥ 0.1 σ⁻¹.
  - Una Rayleigh tiene más del 95 % de su energía en esa franja.
  - Un modo de volumen tiene la fracción de espesor que ocupa la franja: 0.34 a k = 0.15 y
    0.10 a k = 0.5.

## Observables por cuadro
- **E_harm(t) = Σ_λ E_λ:** energía armónica total de la losa.
- **E_true(t) = Σ_losa (ke + pe − pe_0):** energía de la losa según la MD, con pe_0 el pe por átomo
  del primer cuadro.
- **f_hi(t):** fracción de E_harm en modos con ω_λ > ω_h. Con equipartición vale 0.5; una fuente
  de contacto de 5–8 τ la deja muy por debajo.
- **f_S(t):** fracción de E_harm en modos superficiales.
- **E(ω, t):** histograma de E_λ en bandas de 0.5 τ⁻¹, más la temperatura espectral por banda,
  T(ω) = E por modo de la banda. Es descriptivo, para la figura.

## Controles (antes de interpretar)
- **K2a (base y convención):** se construye un campo sintético con un solo modo λ₀ en las
  posiciones reales de la losa, incluidos los bordes. Se hace con tres modos: uno superficial
  y uno de volumen a k ≈ 0.4 en [100], y uno de volumen a k ≈ 0.4 en [110].
  - Se proyecta en 8 instantes de su periodo.
  - Debe dar al menos el 90 % de la energía en λ₀ y sus vecinos de malla (|Δk| ≤ Δk), y
    E_harm constante dentro del 2 % a lo largo del periodo.
  - Si no pasa, se corrige el estimador antes de mirar datos.
- **K2b (armonicidad en la corrida más lineal):** en h10, |1 − E_harm/E_true| < 5 % en promedio
  sobre la ventana. Si no pasa, la base o la referencia están mal y se corrigen antes de seguir.
  En las demás corridas esa diferencia se informa como medida de energía anarmónica, sin regla.
- **K2c (referencia):** E_harm del primer cuadro < 1 % del máximo de E_true. h10 y h17 empiezan a
  volcar ya con Uc > 0.01: es tocar, no contacto pleno.
- **K2d (conservación):** E_true en la ventana constante dentro del 1 %. Es NVE y la bola ya se
  despegó; si falla, t_c está mal elegido.
- **Diagnóstico de bordes** (informado, sin regla): fracción de E_true en átomos a menos de 10 σ de
  un borde lateral, contra t. La base periódica describe mal los modos de borde, así que el error
  de proyección crece con esa fracción. Por eso también se informa E_harm/E_true contra t.

## Estadístico
Pendiente s de una recta por mínimos cuadrados de f_hi(t) contra t en la ventana, en τ⁻¹. Su error
se estima por bootstrap de bloques móviles: bloques de 8 cuadros (2 τ), 2000 remuestras, semilla 11.
Lo mismo, s_S, para f_S(t).

## Reglas de decisión
**R1 (reparto por corrida):**
- «HACIA ARRIBA» si s > 3 se: la energía sube en frecuencia, hacia la equipartición.
- «HACIA ABAJO» si s < −3 se.
- «CONSERVADO» en otro caso. Con este veredicto se informa la cota τ_eq > (0.5 − f̄_hi)/(3 se):
  el tiempo mínimo que tardaría en llegar a la equipartición al ritmo más rápido no excluido.

**R2 (H1: ¿el reparto se acelera con v?):** ajuste lineal s = a + b·v con las 7 corridas.
- «SUBE CON v» si b > 2·se_b.
- «BAJA CON v» si b < −2·se_b.
- «SIN TENDENCIA» en otro caso.
- Se repite con las 5 corridas de bola sólida (v ≤ 1.67).

**Veredicto global:**
- **«APOYA H1»** si R2 da «SUBE CON v», al menos 3 de las 4 corridas con v ≥ 1.6 dan «HACIA
  ARRIBA» y h10 no da «HACIA ARRIBA». Esto último es el suelo lineal: si la corrida más armónica
  también reparte, el reparto puede venir de la base y no de la física.
- **«COMPATIBLE CON H0»** si al menos 6 de las 7 corridas dan «CONSERVADO»; se informa la cota
  τ_eq más baja.
- **«NO CONCLUYENTE»** en cualquier otro caso: se dice cuál condición falló.

**R3 (rama superficial, secundaria):** el mismo test con s_S. El mecanismo de Shugaev predice que
f_S baja tras el contacto (la onda superficial intensa emite paquetes de fonones al volumen) y más
rápido a mayor amplitud. Se dan los veredictos por corrida y la tendencia, con los mismos umbrales.

**R4 (reparto en t_c + 1 τ, descriptivo):** f_S, f_hi y T(ω) contra v. f_S se compara con el 67 %
de Rayleigh de Miller–Pursey; es solo una referencia, porque Miller–Pursey es isótropo y de campo
lejano.

## Lo que esto no cubre
- **«Calor» quiere decir aquí reparto entre modos hacia la equipartición**, no promedio sobre
  réplicas. Con la losa a T = 0 la dinámica es determinista y esa separación no existe; necesitaría
  MD con T > 0 (punto 4 de la pregunta activa).
- **La base es periódica y la losa tiene bordes libres.** Los modos de borde y la difracción en
  las esquinas se proyectan mal; los controles K2b y K2d y el diagnóstico de bordes lo acotan,
  pero no lo eliminan.
- **La ventana es corta:** unos 15 τ tras el contacto. Una anarmonicidad débil puede quedar por
  debajo de la sensibilidad; por eso R1 da una cota y no solo un veredicto.
- Una orientación (canónica) y una trayectoria por velocidad.
- No resuelve en el espacio dónde está la frontera frente/estela. Eso sería la SED local o la
  coherencia por frecuencia de Latour (l_c(ω)): otra declaración, si esta da reparto.

## Salidas
- Código: `scripts/analizar_energia_modos.py`.
- Por corrida: `energia_modos.npz` (f_hi, f_S, E_harm, E_true y E(ω) por cuadro; no versionado).
- Log: `resultados/superficie/energia_modos.log`.
- Figura: `resultados/superficie/fig_energia_modos.png`, con f_hi(t) y f_S(t) para las 7
  corridas, y T(ω) en t_c + 1 τ y en el último cuadro para la v mínima y la máxima.
