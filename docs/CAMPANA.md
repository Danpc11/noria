# La campaña completa

```bash
python3 src/run_campaign.py --preset full --procs 26 --threads 2 --checks --out results
```

Tres presets. Cualquier bandera dada en la línea de comandos gana sobre el
preset, así que `--preset full --sizes 12 16` corre la campaña completa sólo a
dos tamaños.

| preset | tamaños | b | λ | O\*/O_max | semillas | trabajos |
|---|---|---|---|---|---|---|
| `quick` | 12 | 1.6 | 0, 2 | 0.9 | 1 | 7 |
| `size` | 12, 16, 20, 24 | 1.6 | 0, 2 | 0.9 | 3 | 27 |
| `full` | 12, 16, 20, 24 | 1.0, 1.6, 2.4 | 0, 0.5, 1, 2, 5 | 0.85–1.0 | 4 | 108 |

`full` son 48 referencias y 60 trabajos de barrido. Las referencias van primero
y en paralelo entre sí; el resto después.

## Coste

El coste por evaluación del campo crece como O(N³): 2.4 ms a nx = 12, 9 ms a
nx = 16, 30 ms a nx = 20, ~75 ms a nx = 24, en un núcleo. Una celda converge en
10⁴–10⁵ pasos.

| tamaño | por celda (1 núcleo) | celdas en `full` |
|---|---|---|
| nx = 12 | 3–5 min | 36 |
| nx = 16 | 15–25 min | 24 |
| nx = 20 | 50–80 min | 24 |
| nx = 24 | 2–4 h | 24 |

Con `--procs 26` el camino crítico lo marcan las celdas de nx = 24: la campaña
completa cae entre **8 y 14 horas de pared**. `--preset size`, que es lo que de
verdad hay que correr primero, son 2–3 horas.

## Memoria

El objeto pesado es el jacobiano denso E×E más `T`, `S2` y `Ssg`, cuatro
matrices del mismo tamaño:

| nx | N | E | memoria por trabajo |
|---|---|---|---|
| 12 | 144 | 408 | 5 MB |
| 16 | 256 | 736 | 17 MB |
| 20 | 400 | 1160 | 43 MB |
| 24 | 576 | 1680 | 90 MB |
| 40 | 1600 | 4720 | 710 MB |

Con 250 GB caben 26 trabajos hasta nx ≈ 40. Por encima, bajar `--procs`.

## Qué pregunta responde cada familia

| familia | pregunta | lectura |
|---|---|---|
| `ref` | ¿el régimen recíproco se comporta como la teoría? | `x` contra `x_teo`; debe dar 2 + b a cinco decimales |
| `size` | ¿la señal no recíproca sobrevive al límite termodinámico? | `max_im` contra `nx`; si se aplana, hay fenómeno |
| `lam` | ¿cuál es el motor? | Θ contra λ a O\* fijo |
| `ofrac` | ¿influye la interfaz hipóxica? | Θ contra `perimeter` a λ fijo |
| `reconcile` | ¿cuánta no convexidad hay? | dispersión de `D` entre arranques |
| `cooption` | ¿reproduce el calibre del glioma? | `st_d_max_um` contra 27.2 → 57.6 → 186.2 |

La de `size` es la que decide si hay trabajo. Correrla primero:

```bash
python3 src/run_campaign.py --preset size --procs 26 --threads 2 --out results
```

## Filtrado obligatorio antes de cualquier figura

`collect.py` escribe la columna `usable`, que vale 1 sólo si la fila convergió
(`trustworthy`) **y** el estado no está en la frontera del conjunto hipóxico
(`hyp_margin > 1e-6`). Fuera del punto fijo la restricción tangente no es
legítima y Θ no tiene contenido.

```python
import pandas as pd
d = pd.read_csv("results/summary.tsv", sep="\t")
d = d[d.usable == 1]
```

## Reanudación

Un trabajo cuya referencia `.npz` ya existe se salta salvo `--force`. Cada celda
guarda su propio `.npz` y continúa desde él, de modo que una celda de nx = 24
que no quepa en el tiempo de pared se termina en una segunda pasada con el mismo
comando.
