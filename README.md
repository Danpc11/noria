# noria

Remodelado vascular no recíproco sobre redes de flujo con presupuesto.
Adaptación por cizalla acoplada a un segundo canal sensorial a través del
tejido, criterio invariante de no integrabilidad y certificado de pasividad.
Todo el código está en `src/`; las notas teóricas y las auditorías, en `docs/`.

*Noria*: máquina hidráulica de circulación continua.


## Artículo: qué vasos puede sostener la cizalla

    python3 src/run_bound.py --procs 50 --reps 48 --out results/bound     # simulaciones, reanudable
    python3 src/run_real.py --data ~/data --out results/bound/real.json   # redes medidas
    python3 src/run_pre_states.py ../cost-convexity results/bound/pre_states.json      # óptimos de PRE
    python3 src/run_fate.py --repo ../vascular-shear-setpoint --reps 4 --out results/bound/fate.json
    python3 src/run_removal.py results/bound/removal.json
    python3 src/run_map.py ~/data results/bound/maps.json              # coordenadas para los mapas
    python3 src/check_proof.py                                         # comprobación de la demostración
    python3 src/run_tumor.py --procs 50 --reps 12 --out results/bound/tumor.jsonl     # angiogénesis tumoral y bloqueo
    python3 src/run_collapse.py results/bound/collapse.json results/bound/tumor_snap.json
    python3 src/run_reanimate.py ~/data/osf_zh9eu/spatialGraph_RIN.am results/bound/reanimate.json results/bound/reanimate_map.npz
    python3 src/run_diam.py results/bound/real.json results/bound/reanimate.json results/bound/diam.json
    python3 src/run_blockade.py --data ~/data/TDA-Tumour-Vasculature --out results/bound/blockade.json  # MC38 y KPL-4
    python3 src/bypass_test.py red.csv --alpha 0.5                       # prueba para cualquier red
    python -m pytest tests -q                                           # comprobaciones rapidas
    python3 src/run_snap.py results/bound/snaps.json                     # redes de la Fig. 2D
    python3 src/make_figures.py results/bound paper/figures

Con 2 núcleos y 12 réplicas las simulaciones tardaron 10 minutos. `relax.c` se compila
solo con gcc; sin gcc se usa la versión en Python, que da lo mismo y es más lenta. Las
redes medidas se clonan de github.com/secomb (rutas en `run_real.py`); el tumor completo es spatialGraph_RIN.am de doi.org/10.17605/OSF.IO/ZH9EU. El teorema está en
`docs/FORMALISMO.md` §26 y el manuscrito en `paper/`.

## Install

```
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

## Quick check

```
python3 src/run_experiment.py ref  --nx 12 --b 1.6 --max-steps 20000 --out /tmp/smoke
python3 src/run_experiment.py cell --nx 12 --b 1.6 --lam 2 --max-steps 20000 --out /tmp/smoke
python3 src/collect.py --out /tmp/smoke
```

`ref` escribe el estado sano de referencia que el resto lee. Correrlo siempre
primero para cada `(nx, b, domain-seed)`.

## Full campaign

```
python3 src/run_campaign.py --preset size --procs 26 --threads 2 --out results
python3 src/run_campaign.py --preset full --procs 26 --threads 2 --checks --out results
```

Tres presets: `quick` (7 trabajos, humo), `size` (27, escalado con el tamaño,
2–3 h) y `full` (108, campaña completa, 8–14 h de pared con 26 trabajadores).
Cualquier bandera explícita gana sobre el preset. Coste, memoria por tamaño y
qué pregunta responde cada familia, en `docs/CAMPANA.md`.

`run_campaign.py` lanza cada experimento como subproceso independiente con
`--procs` trabajadores. Los trabajos `ref` van primero (escriben la referencia
que leen los demás); el resto corre en paralelo después. `collect.py` se llama
al final y escribe `results/summary.tsv`, donde `D_ratio` es la disipación de
cada red relativa al estado sano del mismo `(nx, b, semilla)` y `usable` marca
las filas que de verdad se pueden usar.

Banderas útiles (`--help` las lista todas):

```
--sizes 12 16 20 24          tamaños del enrejado (lado nx; mínimo 12)
--b 1.6                      exponentes de coste; gamma = b/2
--lams 0 0.5 1 2 5           ganancia morfogénica ABSOLUTA
--lam 2                      lambda del punto de operación
--o-fracs 0.85 0.9 0.95 1.0  umbral FÍSICO de oxígeno, O*/O_max del estado sano
--domain-seeds 0 1 2         sin efecto si todos los nodos son sumideros
--ld-rel 0.20 --lm-rel 0.15  longitudes de difusión / lado del dominio
--max-steps 200000           presupuesto de pasos por relajación
--open-boundary              enrejado abierto (por defecto: periódico transversal)
--skip ref cooption          dejar fuera familias de experimentos
--checks                     correr la suite de verificación al final
--dry-run                    imprimir la lista de trabajos
```

### Fijado de hilos, que es lo que decide el escalado

numpy/OpenBLAS fija su número de hilos **al importarse**, así que la única forma
fiable de controlarlo por trabajo es arrancar cada uno con su propio entorno;
`run_campaign.py` lo hace. Regla práctica:

```
procs * threads  ~  número de NÚCLEOS FÍSICOS
```

En 53 núcleos / 104 hilos, `--procs 26 --threads 2`. El trabajo es BLAS denso y
el hyperthreading no ayuda. Sin esto, 26 trabajos abren 104 hilos cada uno y el
barrido tarda más que en serie.

**Memoria.** El objeto pesado es el jacobiano denso E×E más tres matrices del
mismo tamaño. A nx = 12 son unos 5 MB por trabajo; a nx = 24, unos 90 MB; a
nx = 40, unos 740 MB. Con 250 GB caben 26 trabajos hasta nx ≈ 40; por encima,
bajar `--procs`.

**Coste.** Una evaluación del campo cuesta O(N³): 2.4 ms a nx = 12, 9 ms a
nx = 16, 30 ms a nx = 20 en un núcleo. Una celda converge en 10⁴–10⁵ pasos.

## Single experiments

```
python3 src/run_experiment.py <exp> --nx NX --b B [--lam L] [--O-frac F] [--out DIR] ...
```

`<exp>` es uno de `ref`, `cell`, `size`, `lam`, `ofrac`, `reconcile`,
`cooption`. Cada corrida añade una fila a `DIR/<exp>.tsv` y guarda el estado de
la red como `.npz`, de modo que una celda grande se puede reanudar en varias
sesiones cortas si el tiempo de pared no da.

| exp | qué hace |
|---|---|
| `ref` | estado sano de referencia (λ = 0). Primero, siempre |
| `cell` | un punto fijo con λ > 0: el experimento básico |
| `size` | la misma celda a varios `nx`: escalado con el tamaño |
| `lam` | barrido de λ a O\* fijo; separa el motor del efecto |
| `ofrac` | barrido del umbral físico de oxígeno a λ fijo |
| `reconcile` | dinámica contra optimizador estático (protocolo del paper B) |
| `cooption` | cooptación de vasos del huésped por estadios |
| `grow` | angiogénesis: relajar, brotar, relajar; mide el **recambio** |
| `tumor` | ventana de viabilidad angiogénica en el consumo tumoral (§25) |

**El tumor tiene dos mandos, no uno.** `--cons-amps` multiplica el **consumo de
oxígeno** del disco tumoral y `--dem-amp` su **extracción de perfusión**. Hacen
cosas opuestas sobre la señal angiogénica: como la fuente de oxígeno es
proporcional al caudal, subir sólo la extracción apaga la hipoxia y lo que
queda es un cortocircuito hidráulico. Un tumor es las dos cosas a la vez
(`docs/FORMALISMO.md` §25.2).

**Brote colectivo.** `--sprout-by path` abre una **anastomosis entera** en vez
de aristas sueltas: `path_candidates` busca rutas de aristas muertas con dos
ramas disjuntas desde un nodo hipóxico, y `sprout_path` se queda con la que el
campo de adaptación premia más. Es un oráculo, no biología, y así se declara:
sirve para separar "el modelo no admite brotes" de "la señal no sabe
encontrarlos" (§25.1).

**Tejido por elementos finitos.** `--tissue fem` sustituye el laplaciano del
grafo por P1 con masa consistente sobre los triángulos del enrejado
(`src/fem_tissue.py`). Medido contra la función de Green exacta, el error en la
longitud de difusión cae de ~65 % a ~14 % y **deja de derivar con el tamaño**,
que era el defecto que contaminaba el barrido de `size` (`docs/FORMALISMO.md`
§23). El jacobiano analítico sigue exacto a 1.5·10⁻⁷. El valor por defecto sigue
siendo `graph` para no invalidar la serie ya corrida.

### Convenios que el código impone

* **λ en absoluto**, no en múltiplos de λ_eq: λ_eq varía un factor 17 con O\*,
  que es la variable de control, y normalizarlo confunde el experimento
  (`docs/FORMALISMO.md` §17).
* **O\* es un umbral físico** y la fracción hipóxica es una salida (§16.1).
* **La difusión se da como fracción del lado del dominio** y se recalcula a cada
  tamaño; con D fijo, un barrido de tamaño cambia la física (§16.2).
* **Contorno periódico en la transversal** por defecto: deja sólo entrada
  arterial y salida, que es lo que un corte de tejido perfundido tiene (§16.6).
* **Θ sólo se reporta en puntos fijos convergidos.** Toda fila lleva `kkt` y
  `trustworthy`; `collect.py` añade `usable`. Fuera del punto fijo la
  restricción tangente no es legítima (§2).

## Verification suite

```
python3 src/run_checks.py --out results          # todas
python3 src/run_checks.py --list                 # qué hace cada una
python3 src/run_checks.py --only C3 C7 C11       # un subconjunto
python3 src/run_campaign.py --procs 26 --checks  # campaña y después checks
```

Escribe `results/checks.tsv` con una fila por comprobación: la cantidad medida,
el valor que exige la teoría, la desviación, la tolerancia y una bandera de
aprobado. El código de salida es 1 si alguna falla, así que sirve de puerta.

```
C1  principio de Thomson: dD/dk_e = -l_e <Q_e^2>/k_e^2
C2  el presupuesto se conserva IDÉNTICAMENTE en k: grad(V).f = 0
C3  identidad derivada grad(V)^T J + l g''(k) f = 0
C4  lambda = 0 es flujo gradiente SOBRE la variedad
C5  compuerta del árbol: T = I, dQ/dk = 0, espectro real
C6  continuidad del canal conducido en rho -> 0
C7  jacobiano analítico contra diferencias finitas, 7 combinaciones
C8  Theta invariante bajo semejanza diagonal; Omega no
C9  ley de Murray y x = 2 + b en el régimen recíproco
C10 J es AFÍN en lambda (lo supone el criterio de pasividad)
C11 S' simetrizable con demanda única y NO con demanda fluctuante
C12 los operadores tisulares conmutan => W simétrica
C13 el refinamiento del PASO baja el residuo; más pasos, no
C14 geometría: fracción de borde y escalado de la difusión
C15 FEM P1: prueba de parche exacta y longitud de difusión frente al continuo
```

C8, C11, C13 y C14 informan además de verificar. C13 mide el suelo de residuo
que fija el integrador explícito, que es la incertidumbre sistemática de todo
Θ. C14 reporta la fracción de borde: por debajo de nx = 12 el borde domina el
dominio e invalida cualquier medida de interfaz interna.

## Outputs

```
results/<exp>.tsv        una fila por corrida
results/*.npz            conductancias y aristas vivas de cada red
results/summary.tsv      todo junto, rebaseado (collect.py)
results/checks.tsv       una fila por verificación (run_checks.py)
results/logs/            salida de cada subproceso de la campaña
```

## Estado del trabajo

Conviene leerlo antes de usar cualquier número.

**Demostrado y verificado:** el jacobiano analítico de toda la cadena
κ → Q → O₂ → hipoxia → morfógeno → κ; el lema del árbol (T = I ⇒ ∂Q/∂κ ≡ 0);
la conservación idéntica del presupuesto y su corolario; que λ = 0 es flujo
gradiente sobre la variedad; Murray y x = 2 + b con coste homogéneo; la
invariancia de Θ frente a Ω; la conmutación de los operadores tisulares; la
afinidad de J en λ.

**Refutado en el propio trabajo:** la compuerta topológica (b₁ > 0 no es
necesario); la hipótesis de la demanda fluctuante; Λ = I ⇒ espectro real; y el
perímetro de la interfaz hipóxica como causa de Θ, que resulta anticorrelacionar
con él en las dos direcciones del barrido.

**Abierto:** si la señal no recíproca sobrevive al límite termodinámico (máx|Im|
se aplana entre nx = 16 y 20, pero son tres puntos); y el remodelado perpetuo.

> **Corrección (23 dic 2026).** La ventana y la comparación entre brote suelto y
> colectivo que se describen abajo dependían de un calibre de siembra fijo y de una red
> congelada. No son resultados generales: ver la nota al inicio de §25 del formalismo.

**La angiogénesis prende, en una ventana.** Con aristas sueltas el recambio es
cero con las cuatro reglas de selección y todos los calibres probados, porque
**Spearman(morfógeno, f) = −0.805, P = 3.3·10⁻⁹**: la señal apunta donde el
brote no sobrevive (§24). Abrir una anastomosis entera en vez de aristas
sueltas reduce el déficit de un factor mil a un 8 %, y añadir **consumo**
tumoral lo cierra: el brote es viable entre 1.5 y 5 veces el consumo sano, y
deja de serlo por encima. Quien lo paga es el morfógeno, no la cizalla, que es
constante en todo el rango.

La ventana se cierra por arriba porque el presupuesto es duro: λm entra en el
empuje de toda arista y μ, el precio del presupuesto, lo renormaliza, de modo
que una subida **global** del morfógeno se cancela a sí misma. Lo que abre un
vaso es el **exceso local** de señal sobre la media de la red, y ese exceso cae
de 2.71 a 1.24 al hipoxiar todo el dominio. Predicción: un núcleo tumoral muy
hipóxico vasculariza peor por unidad de VEGF que un borde moderadamente
hipóxico, a masa endotelial fija.

Con el protocolo correcto (adaptar la red al tumor primero, brotar después) las
dos aristas sembradas a 0.2 × la mediana sobreviven y terminan en 2.70 y
1.31 × la mediana. Sembrar a la vez que se enciende el tumor las mata, aunque
el campo sea positivo en la siembra. Figura: `results/noria_angiogenesis_window.png`.

Esto es una demostración de que el mecanismo existe, no un resultado: n = 1
semilla, un enrejado, un punto de operación, tejido de grafo, y kkt entre
1.3·10⁻⁵ y 1.7·10⁻⁵, por encima del umbral de confianza. Faltan réplicas de
semilla, la ventana a FEM y contra el tamaño, y una regla de crecimiento que un
vaso pueda ejecutar en lugar del oráculo (`docs/FORMALISMO.md` §25).

Detalle completo, con las tres auditorías y lo que hay que retractar del
borrador, en `docs/FORMALISMO.md`. El encuadre en la literatura de fronteras
libres, control no colocado y sistemas proyectados, en `docs/MODELO.md`. La
revisión bibliográfica y las vías de generalización, en `docs/LITERATURA.md`.
