# Formalismo

Enunciado preciso del modelo como sistema dinámico restringido, con lo que está
demostrado, lo que está comprobado numéricamente y lo que queda abierto
claramente separados. Todos los números citados salen de `audit.py`.

---

## 1. El sistema es suave **a trozos**, y los trozos hay que nombrarlos

Esto es lo que faltaba en el borrador y es la raíz de casi todos los problemas.
El campo de adaptación no es suave en ℝ^E. Es suave en el interior de celdas
determinadas por dos datos combinatorios:

* el **soporte** σ ⊆ E, el conjunto de aristas vivas (κ_e > κ_min);
* el **conjunto hipóxico** Λ = diag(1_{h_i > 0}) ∈ {0,1}^{N×N}, el proyector
  sobre los nodos donde O_i < O\*.

En el interior de una celda (σ, Λ) fijos, el campo es C^∞. En las fronteras no es
diferenciable: al cruzar ∂σ una arista muere, al cruzar ∂Λ un nodo entra o sale
de la hipoxia. **Todo enunciado espectral es un enunciado dentro de una celda.**

Consecuencias operativas, ya implementadas:

* El jacobiano se calcula con (σ, Λ) congelados. Es la derivada correcta en el
  interior, y una derivada lateral en la frontera.
* `hypoxia_margin` = mín_i |O_i − O\*| / O\* mide la distancia a ∂Λ. Si es ~0, Θ
  no significa nada en ese estado.
* La muerte es absorbente, lo que convierte σ en monótono decreciente y hace la
  trayectoria concatenación finita de trozos suaves.

Espacio de estados: la variedad de presupuesto
**M**(V₀) = { κ ∈ ℝ^E_{>0} : V(κ) = Σ_{e libre} ℓ_e g(κ_e) = V₀ },
con g(κ) = κ^γ + c_w κ^{γ_w} (coste de pared; c_w = 0 recupera el homogéneo).

---

## 2. Teorema 1 — el presupuesto se conserva idénticamente, no sólo sobre M

**Enunciado.** Con μ definido por μ = Σ_σ w_e dr_e / (η Σ_σ ℓ_e g′(κ_e)²),
w = ℓ g′(κ), el campo f = dr − η μ g′(κ) satisface ∇V·f = 0 **para todo κ**, no
sólo sobre M(V₀).

*Demostración.* ∇V·f = Σ_σ ℓ g′ (dr − ημ g′) = num − μ·den = 0 por definición
de μ. ∎

Verificado: residuo relativo 1.4·10⁻¹⁵ sobre estados aleatorios, con y sin coste
de pared, con y sin canal conducido (A2).

**Corolario (y es el que importa).** Derivando la identidad respecto de κ:

> **∇Vᵀ J + ℓ·g″(κ)⊙f = 0**

Verificado a 2.7·10⁻²¹ (A3). El segundo término se anula **únicamente en el punto
fijo**. Luego:

* En un punto fijo, ∇Vᵀ J = 0: el ortogonal euclídeo de ∇V es J-invariante, la
  restricción tangente está bien definida, y spec(J) = {0} ∪ spec(Z ᵀJZ).
* **Fuera del punto fijo la restricción tangente no es legítima.** Medido: con
  residuo ‖f‖/κ ≈ 2·10⁵, ‖∇Vᵀ J‖ normalizado vale 4·10⁻⁴ en vez de 10⁻¹⁵.

Por eso Θ viene acompañado de su residuo KKT y de la bandera `trustworthy`. Sin
esa condición, Θ es un número sin contenido.

---

## 3. Teorema 2 — λ = 0 es flujo gradiente **sobre la variedad**

**Enunciado.** Con λ = 0, la restricción de J al tangente de M(V₀), blanqueada
por la métrica M = diag(η/ℓ), es simétrica. El flujo es gradiente riemanniano de
la disipación D sobre M(V₀), y D es función de Liapunov.

El ingrediente es el principio de Thomson: ∂D/∂κ_e = −ℓ_e⟨Q_e²⟩/κ_e², el
gradiente total coincide con el parcial a caudal fijo. Verificado a 2.1·10⁻⁸ (A1);
la simetría del tangente blanqueado, a 4.8·10⁻¹⁶ (A4).

Nótese que J **completo** no es simétrico: lleva un término de rango uno
−η ∇V ⊗ dμ. La simetría vive en el tangente, no en ℝ^E. El borrador enunciaba la
simetría sin la restricción, lo cual es falso tal cual.

---

## 4. Lema — en un árbol la sensibilidad de caudales se anula exactamente

Con T = diag(C)·B·L⁺·Bᵀ la matriz de corrientes de transferencia:

> ∂Q_e/∂κ_f = δ_ef · Q_e/κ_e − (Q_f/κ_f) · T_ef

En un árbol, inyectar corriente a través de f sólo mueve corriente por f, luego
**T = I**, los dos términos se cancelan y ∂Q/∂κ ≡ 0. Verificado: máx|T−I| =
7.5·10⁻⁸ (A5).

Para el ensemble de Corson–Katifori, T **no depende de la realización**, de donde
las fórmulas cerradas ∂⟨Q²⟩/∂κ y ∂⟨|Q|⟩/∂κ del README §2.

---

## 5. Teorema 3 — la compuerta topológica, corregida

Aquí es donde el formalismo cambia el resultado del borrador. **La compuerta
topológica, tal como está enunciada, es falsa.**

### 5.1 La estructura real del bloque morfogénico

Con (σ, Λ) fijos, el jacobiano del brazo morfogénico es

> J_morf = − A · G_m · **Λ** · G_O · Aᵀ · S′,  con S′ = ∂s/∂κ

donde A = A_en, Aᵀ = A_ne, G_O = (kI + D_O L)⁻¹ y G_m = (I + D_m L)⁻¹.

El punto que el borrador pasa por alto: **G_m y G_O conmutan**, porque ambos son
funciones racionales del mismo laplaciano tisular L. Luego A G_m G_O Aᵀ es
simétrica definida positiva. La composición de los dos canales **no** es la
fuente de asimetría: la fuente es Λ, que no conmuta con ellos.

G_m Λ G_O es simétrica ⟺ Λ conmuta con G_m y G_O ⟺ **Λ = 0 ó Λ = I**.

### 5.2 Lo que dicen los números

Malla con 21 bucles, mismo estado, λ = 4, sólo cambia el conjunto hipóxico:

| conjunto hipóxico | b₁ | fracción hipóxica | nº complejos | Θ |
|---|---|---|---|---|
| Λ = I (todo hipóxico) | 21 | 1.00 | **0** | 0 |
| Λ parcial | 21 | 0.49 | **14** | 1.1·10⁻² |
| Λ = 0 (sin hipoxia) | 21 | 0.00 | **0** | 0 |

Árbol generador (b₁ = 0), mismo barrido:

| | b₁ | fracción hipóxica | nº complejos | Θ |
|---|---|---|---|---|
| Λ = I | 0 | 1.00 | 0 | 0 |
| Λ parcial, q = 0.75 | 0 | 0.73 | **2** | 1.2·10⁻² |
| Λ parcial, q = 0.50 | 0 | 0.49 | **2** | 1.4·10⁻² |
| Λ parcial, q = 0.25 | 0 | 0.24 | **2** | 1.4·10⁻² |

Y con Λ = I la realidad del espectro es **estructural, no un efecto de brecha**:
se mantiene exacta a λ = 4, 40, 400 y 4000.

### 5.3 RETRACTACIÓN de la versión anterior de este apartado

En la versión anterior enuncié que b₁ > 0 no es necesario y que la condición es
Λ ∉ {0, I}. **Lo retiro.** Los espectros sobre los que lo basé estaban
calculados en estados que no son puntos fijos del campo con λ > 0: tomaba el
punto fijo del campo λ = 0, encendía λ y diagonalizaba ahí mismo. Por el
corolario de §2, fuera del punto fijo ∇VᵀJ ≠ 0, la restricción tangente no es
legítima y Θ no tiene contenido. Me pasó exactamente lo que el propio borrador
documenta en §5.2.1: un número convincente producido por un estado mal resuelto.

Rehecho sobre puntos fijos genuinos del campo con λ > 0, el árbol da Θ = 0 en
todos los casos que convergen, y el conjunto hipóxico deja de ser algo que se
pueda imponer: al relajar, la red se reorganiza y Λ sale propio por sí solo
(imponiendo O\* para Λ = I se llega a un punto fijo con fracción hipóxica 0.58).

**Estado actual de la compuerta: no refutada y no confirmada.** Para decidirla
hace falta el barrido grande con la bandera `trustworthy` activa, descartando
toda celda que no converja. Lo que sí queda establecido es §5.1: la razón que da
el borrador para la asimetría es falsa, aunque la conclusión pueda sobrevivir
por otro motivo.

### 5.4 Por qué esto es mejor, no peor

La afirmación «0 celdas con b₁ = 0 y espectro complejo en 36 celdas, incluyendo
árboles a λ = 16» es, casi con seguridad, un artefacto del diseño del barrido: en
las celdas de árbol con λ grande la red es tan escasa que **todo el tejido queda
hipóxico**, Λ = I, y la compuerta se cumple por la razón equivocada. Hay que
rehacer ese barrido registrando la fracción hipóxica en cada celda; `run_theta.py`
ya la guarda.

A cambio, la lectura biológica mejora mucho:

* **Tejido sano:** el relevo resuelve la hipoxia, Λ → 0, el brazo morfogénico se
  apaga y el sistema es variacional. Protegido.
* **Hipoxia global uniforme** (isquemia difusa, desarrollo temprano): Λ = I, el
  campo morfogénico es un forzamiento sin interfaz, y el sistema **sigue siendo**
  variacional. Protegido, y esto es una predicción no trivial.
* **Tumor:** hipoxia en parches, con frontera dentro del tejido. Λ propio. No
  variacional.

Es decir, la obstrucción no la crea la cantidad de hipoxia sino su **frontera**.
Un tumor hipóxico por igual en todas partes sería variacional; lo que rompe el
principio es la coexistencia de regiones perfundidas y no perfundidas. Eso es
mucho más cercano a lo que se observa, y es medible: la cantidad relevante no es
b₁ sino el **perímetro del conjunto hipóxico** en la histología.

Y encaja con la hipótesis del cortocircuito de Pries–Secomb: un lecho con
cortocircuitos funcionales es exactamente un lecho con hipoxia en parches junto a
regiones sobreperfundidas.

### 5.5 Lo que sigue siendo cierto del resultado original

El Lema §4 es correcto y es el núcleo técnico: en un árbol ∂Q/∂κ ≡ 0 y el brazo
de cizalla es exactamente diagonal. Lo que no se sigue es la conclusión: la
diagonalidad del brazo de cizalla no basta si Λ es propio, porque la asimetría
entra por el canal tisular y no por los caudales.

---

## 6. El canal conducido, y una inconsistencia abierta

El canal conducido S = (I − ρW)⁻¹d con W subestocástica por filas es
manifiestamente direccional. Esperaba que rompiera la compuerta incluso con
Λ = I. Los números no son limpios:

* árbol, Λ = I, ρ = 0.7: **12 autovalores complejos**, Θ = 1.4·10⁻⁴;
* malla con 21 bucles, Λ = I, ρ = 0.7, λ = 4 y 400: **0 complejos**, Θ = 0.

Los dos estados no son comparables (uno es un árbol impuesto, el otro un estado
relajado), así que **no concluyo nada**: es la primera celda que hay que mirar
del barrido grande, con los dos estados generados por el mismo protocolo. Lo
anoto como abierto en vez de elegir el número que me conviene.

---

## 7. Por qué las normas engañan, cuantificado

A8 del audit es la justificación empírica de §4.3 del borrador. Sobre el mismo
jacobiano, una semejanza diagonal aleatoria:

| | antes | después |
|---|---|---|
| Θ (invariante) | 2.809595·10⁻² | 2.809595·10⁻² |
| Ω = ‖antisim‖/‖sim‖ | 0.040 | 0.471 |

Y en §5.2: con Λ = I el bloque morfogénico tiene asimetría de norma **0.18** en
un estado genérico y **cero** autovalores complejos. La norma dice que el campo
es asimétrico; el espectro dice que es simetrizable. El espectro tiene razón.

---

## 8. Lo que el formalismo todavía no cubre

1. **Θ está mal condicionado cerca de la marginalidad**, que es justo donde
   interesa medirlo: el denominador máx|Re μ| → 0. Es invariante bajo semejanza,
   sí, pero no es una buena coordenada cerca de la bifurcación. La sustitución
   correcta es la descomposición de fuerzas f = −a∇V_q + l con el cuasipotencial
   de Freidlin–Wentzell: ‖l‖/‖a∇V_q‖ es global y no tiene denominador que se
   anule (`LITERATURA.md` §5).
2. **Dinámica en las fronteras de celda.** El sistema es suave a trozos; la
   concatenación está bien definida porque la muerte es absorbente, pero las
   transiciones de Λ pueden ser recurrentes y no hay teoría aquí. Es el marco de
   los sistemas de Filippov y nadie lo ha aplicado a este problema.
3. **Existencia y unicidad del punto fijo.** No hay unicidad: el coste es cóncavo
   en el rango fisiológico (α = γ ≤ 0.5), el conjunto factible no es convexo
   (paper B) y la dinámica y el optimizador estático encuentran soportes
   distintos. Todo enunciado es sobre *un* punto fijo, alcanzado por *un*
   protocolo.
4. **Si Λ = I implica espectro real en general.** Comprobado a λ = 4000 en
   estados genéricos y relajados, con y sin bucles, pero sin demostración. El
   paso que falta: con Λ = I el bloque es −W·S′ con W simétrica definida
   positiva; W S′ tiene espectro real si S′ es simetrizable de forma compatible,
   y S′ tiene asimetría de norma 0.55, luego la simetría no es obvia. Es una
   conjetura con soporte numérico fuerte, y demostrarla o refutarla es la
   pregunta técnica más limpia que deja este trabajo.

---

## 9. Qué hay que rehacer en el borrador

| en el borrador | qué pasa |
|---|---|
| §4.4 «b₁ > 0 es condición necesaria» | **Falso.** Sustituir por Λ ∉ {0, I}. |
| §4.4 «en un árbol el morfogénico es W·D con W simétrica» | Cierto sólo si Λ ∈ {0, I}. |
| §4.2 «la composición de dos operadores distintos no es simétrica» | **Falso** aquí: G_m y G_O conmutan. La asimetría la mete Λ. |
| §5.3 «0 celdas con b₁ = 0 y espectro complejo en 36 celdas» | Probable artefacto: esas celdas tienen Λ = I. Rehacer registrando la fracción hipóxica. |
| §4.1 «el jacobiano blanqueado es simétrico» | Cierto en el tangente al presupuesto, no en ℝ^E. |
| §4.3 Θ como orden-parámetro | Correcto y bien justificado (A8), pero mal condicionado cerca de la bifurcación. |
| §7 «la compuerta sin excepciones» | Hay que retirarlo hasta rehacer el barrido. |
| §5.1 ley de Murray, exponentes | Correcto, y ahora exacto: p = 1.50000 y 1.33334. |


---

## 10. La simetría: demostrada en un caso, refutada en general

La pregunta abierta de §8.4 queda resuelta. El resultado no es el esperado y
señala a un culpable distinto.

### 10.1 Los dos operadores tisulares conmutan (demostrado)

G_O = (kI + D_O L)⁻¹ y G_m = (I + D_m L)⁻¹ son funciones racionales del mismo
laplaciano L, luego conmutan, y W = A·G_m·G_O·Aᵀ es simétrica positiva
semidefinida de rango ≤ N. Verificado: asimetría de W = 2.8·10⁻¹⁶, rango 49 con
E = 120 y N = 49.

**Consecuencia:** el espectro no nulo de W·S′ coincide con el de
(G_m G_O)·(Aᵀ S′ A), un producto N×N de una matriz simétrica definida positiva
por M = Aᵀ S′ A. Si M fuese simétrica, el espectro sería real. Medido:
asimetría de M = 0.39. La condición suficiente falla.

### 10.2 Con demanda única, S′ **es** simetrizable (demostrado)

Con una sola realización de demanda, σ_e = sgn(Q_e) está fijo y

⟨sgn(Q_e) Q_f⟩ = σ_e σ_f |Q_f|.

Sustituyendo en ∂q/∂κ y usando T_ef = (κ_e/ℓ_e)Φ_ef con Φ = B L⁺ Bᵀ simétrica,
la parte de fuera de la diagonal se factoriza exactamente:

> **S′_off = diag(a)·Φ·diag(b)**, con a_e = −β χ_e κ_e σ_e, b_e = σ_e |Q_e| / κ_e

y el signo es el mismo en todas las aristas:

> a_e b_e = −β χ_e |Q_e| < 0 para toda e.

Luego con D = diag(√|b/a|) se tiene D S′ D⁻¹ = −diag(c)·Φ·diag(c) + diagonal,
que es simétrica. **S′ es diagonalmente simetrizable.** Verificado: 0 pares con
S′_ef S′_fe < 0, y asimetría residual tras simetrizar **7.8·10⁻¹⁴**.

### 10.3 Con demanda fluctuante la simetría se rompe, y es irreparable

Con el ensemble de Corson–Katifori, ⟨sgn(Q_e) Q_f⟩ ya no factoriza. El efecto es
cualitativo, no cuantitativo:

| | pares con S′_ef S′_fe < 0 | asimetría tras simetrizar |
|---|---|---|
| una realización | **0.000** | 7.8·10⁻¹⁴ |
| ensemble completo | **0.204** | 1.6·10⁻¹ |

El 20.4 % de pares con producto negativo es una **obstrucción que ninguna
semejanza diagonal puede quitar**: la condición S′_ef S′_fe > 0 es necesaria
para la simetrizabilidad diagonal y una diagonal no cambia el signo del producto.
Y en efecto, con Λ = I el bloque morfogénico W·S′ tiene **8 autovalores
complejos de 120** en un estado genérico.

### 10.4 Conclusión

> **La conjetura Λ = I ⇒ espectro real queda REFUTADA.**
>
> Y el culpable no es el que señalaba el borrador. No es la composición de dos
> operadores tisulares distintos — conmutan. Es la **demanda fluctuante**: el
> promedio sobre cargas destruye la factorización que hace simetrizable a S′.

Esto es, si se confirma en el barrido, mucho más interesante que la versión
original, porque la demanda fluctuante es exactamente el ingrediente que
Corson y Katifori identificaron como la causa de que aparezcan **bucles**. El
mismo ingrediente compraría la redundancia topológica y rompería la estructura
variacional. Eso explicaría la correlación entre bucles y Θ > 0 que el borrador
observó, **sin** que los bucles sean la causa: serían el otro efecto de la misma
causa.

Es una hipótesis con una prueba limpia y barata: correr el barrido de Θ con
demanda **estacionaria** (una sola realización) frente a demanda fluctuante, a
igual topología y presupuesto. Si Θ = 0 en todas las celdas estacionarias y
Θ > 0 sólo con fluctuación, queda establecido.

### 10.5 Lo que todavía no está probado

Todo lo de §10 es sobre el **bloque morfogénico aislado en un estado genérico**,
no sobre el jacobiano completo en un punto fijo. Que S′ no sea simetrizable no
implica que el campo completo no lo sea: el flujo λ = 0 tiene S′ igual de
asimétrico y sin embargo es gradiente sobre la variedad (Teorema 2), porque la
asimetría se cancela contra la del brazo de cizalla. La pregunta que queda es si
esa cancelación sobrevive a λ > 0, y **sólo puede responderse en puntos fijos
convergidos**.


---

## 11. Intento de confirmación: resultado

`run_confirm.py` evalúa Θ **sólo en puntos fijos convergidos** del campo con
λ > 0, con la bandera de convergencia activa y el contraste controlado. Red
triangular pequeña, γ = 1.2 (b = 2.4), suelo κ_min alto para que ninguna arista
muera y el soporte quede fijo.

### 11.1 La demanda fluctuante NO es necesaria

Se añadió a `Net` la carga **estacionaria distribuida** (fuente arterial y todos
los sumideros a la vez, una sola realización): la carga clásica de Hu–Cai, que a
γ > 1 sostiene bucles. Es lo que permite comparar carga estacionaria y fluctuante
a topología no trivial; con una sola pareja fuente–sumidero el óptimo es siempre
un árbol (Thomson + coste cóncavo, paper B §X) y la comparación es imposible.

| carga | b₁ | hipox | kkt | ncplx | Θ |
|---|---|---|---|---|---|
| fluctuante | 50 | 0.36 | 1.3·10⁻⁶ | 22 | 1.0·10⁻² |
| **estacionaria** | 21 | 0.42 | **4.7·10⁻⁷** | **10** | **2.3·10⁻²** |

> **H_demanda refutada.** Θ > 0 con demanda estacionaria, en un punto fijo
> convergido a 5·10⁻⁷. La fluctuación no es necesaria.

Lo de §10 sigue siendo cierto como álgebra —con demanda única S′ es
simetrizable— pero no se transmite al campo completo: la cancelación contra el
brazo de cizalla que hace gradiente al caso λ = 0 no sobrevive a λ > 0, y la
asimetría reaparece por otra vía.

### 11.2 b₁ > 0 NO es necesaria — ahora sí, en puntos fijos

Con el soporte forzado a árbol generador y relajado a punto fijo genuino:

| carga | λ/λ_eq | b₁ | hipox | kkt | ncplx | Θ |
|---|---|---|---|---|---|---|
| fluctuante | 1 | **0** | 0.44 | 1.6·10⁻⁶ | **2** | 4.3·10⁻³ |
| estacionaria | 1 | **0** | 0.52 | **7.3·10⁻⁷** | **2** | **1.4·10⁻²** |
| fluctuante | 8 | **0** | 0.16 | 3.4·10⁻⁶ | **4** | 6.0·10⁻² |
| estacionaria | 8 | **0** | 0.16 | 7.3·10⁻⁶ | **2** | 3.8·10⁻² |

> **La compuerta topológica queda refutada.** Un árbol generador, en un punto
> fijo convergido a 7·10⁻⁷, tiene espectro complejo y Θ = 1.4·10⁻².

Esto restablece lo que afirmé y retiré en §5.3, pero ahora con la metodología
correcta. La retractación era justificada: aquellos números venían de estados que
no eran puntos fijos. Estos lo son.

Por qué antes salía Θ = 0 en el árbol: aquellas pruebas estaban a γ = 0.5, donde
la relajación del árbol con λ > 0 no converge. A γ = 1.2 sí converge, y el
espectro es complejo.

### 11.3 Lo único que sobrevive: Λ ∉ {0, I}

Mismo soporte (b₁ = 32), misma carga, misma red; lo único que cambia es O\*:

| | b₁ | hipox | kkt | ncplx | Θ |
|---|---|---|---|---|---|
| Λ = I | 32 | 1.00 | 1.2·10⁻⁵ | **0** | 0 |
| Λ propio | 32 | 0.36 | 1.6·10⁻⁵ | **12** | 2.1·10⁻² |
| Λ = I, λ×4 | 32 | 1.00 | 1.5·10⁻⁵ | **0** | 0 |
| Λ propio, λ×4 | 32 | 0.20 | 5.2·10⁻⁵ | **14** | 1.7·10⁻² |

Contraste limpio, pero **marginalmente convergido** (kkt entre 1.2·10⁻⁵ y
5.2·10⁻⁵, por encima del umbral de 10⁻⁵). No lo declaro confirmado.

### 11.4 Veredicto

> **La teoría, tal como está enunciada en el borrador, NO se puede confirmar.**
> Su resultado estructural central —b₁ > 0 como condición necesaria— está
> refutado en puntos fijos convergidos, y la explicación alternativa por demanda
> fluctuante también. La única condición que sigue en pie es que el conjunto
> hipóxico sea propio, Λ ∉ {0, I}, y está sostenida por un contraste controlado
> pero aún no convergido al umbral.

Lo que **sí** queda establecido y es publicable sin reservas: el Lema del árbol
(T = I ⇒ ∂Q/∂κ ≡ 0), el Teorema 1 y su corolario, el Teorema 2, las leyes de
Murray y x = 2 + b con coste homogéneo, la invariancia de Θ frente a Ω, y la
conmutación de los operadores tisulares que invalida el argumento de §4.2.

### 11.5 Qué falta para cerrar

1. Llevar el contraste de Λ a kkt < 10⁻⁶, lo que a esta red cuesta minutos y a
   n = 144 horas. Es el primer trabajo del cluster.
2. Barrer la fracción hipóxica de forma continua: si la hipótesis es correcta,
   Θ debe anularse en los dos extremos (0 y 1) y ser máximo en medio. Esa forma
   de campana es una firma mucho más fuerte que dos puntos.
3. Medir el **perímetro** del conjunto hipóxico y no sólo su fracción: si lo que
   obstruye es la interfaz, el perímetro debe predecir Θ mejor que la fracción.


---

## 12. El teorema de colocación: lo que se demuestra y lo que se refuta

Ataque directo al enunciado «Λ ∈ {0, I} ⟹ espectro real». Resultado: **una mitad
se demuestra, la otra se refuta, y lo que queda en pie es mejor que el enunciado
original.** Scripts: `thm_collocation.py`, `sweep_interface.py`.

### 12.1 Proposición 1 (demostrada) — la condición de colocación es Λ ∈ {0, I}

G_O = (kI + D_O L)⁻¹ y G_m = (I + D_m L)⁻¹ son funciones racionales del mismo
laplaciano, luego conmutan. El operador tisular del lazo es
M = A·G_m·Λ·G_O·Aᵀ, y

> M es autoadjunto ⟺ G_m Λ G_O = G_O Λ G_m ⟺ Λ conmuta con G_m y G_O ⟺
> **Λ es espectral para L**, lo que en un enrejado conexo ocurre sólo para
> Λ = 0 ó Λ = I.

En el lenguaje del control: **Λ ∈ {0, I} es exactamente la condición C = B\***,
la colocación sensor–actuador. Verificado: asimetría de W = A G_m G_O Aᵀ igual a
2.8·10⁻¹⁶ y rango N.

### 12.2 Proposición 2 (demostrada) — la colocación NO basta

El lazo tiene dos operadores, no uno: J_morf = −λ·M·S′ con S′ = ∂s/∂κ el
operador del lado vascular. Aunque M sea autoadjunto, el producto M S′ tiene
espectro real si S′ es simétrica, y **S′ no lo es**, porque

> s_e = β ℓ_e ⟨|Q_e|⟩ χ(κ_e) **no es un campo gradiente**: incluso si ℓ⟨|Q|⟩ lo
> fuese, multiplicar cada componente por χ(κ_e), función de κ_e sola, destruye
> la gradientidad.

Medido en puntos fijos convergidos: asimetría de S′ entre 0.26 y 0.54, y el
bloque aislado W·S′ tiene autovalores complejos (2, 6 y 16 según el caso)
**incluso con Λ = I**.

### 12.3 Refutación del enunciado fuerte

| caso | kkt | hipox | asim S′ | asim J tangente | complejos | Θ |
|---|---|---|---|---|---|---|
| b = 2.4, Λ = I | 2.2·10⁻⁶ | 1.00 | 0.295 | **1.2·10⁻²** | **2** | 1.1·10⁻³ |
| b = 2.4, Λ propio | 6.9·10⁻⁶ | 0.28 | 0.259 | 1.4·10⁻¹ | 10 | 1.6·10⁻² |
| b = 1.6, Λ = I | 3.4·10⁻⁶ | 1.00 | 0.421 | **6.8·10⁻³** | 0 | 0 |
| b = 1.6, Λ propio | 2.3·10⁻⁶ | 0.20 | 0.525 | 1.1·10⁻¹ | 4 | 3.8·10⁻² |

> **Λ = I no implica espectro real.** A b = 2.4 hay dos autovalores complejos con
> Λ = I, en un punto fijo convergido a 2·10⁻⁶.

Las veces anteriores que salía Θ = 0 con Λ = I era **efecto de brecha**: la
asimetría residual que deja S′ (≈10⁻²) estaba por debajo de las separaciones
entre autovalores. No era estructura. Es el mismo modo de engaño que vengo
corrigiendo desde el principio, y esta vez me tocó a mí dos veces seguidas.

### 12.4 Lo que sí queda, y es el resultado positivo

No hay compuerta binaria de ningún tipo —ni topológica (b₁, refutada en §11) ni
interfacial (Λ, refutada aquí)—. Hay un **orden-parámetro continuo**: el
**perímetro de la interfaz hipóxica**, el número de enlaces del tejido con un
extremo hipóxico y el otro no.

| cuantil de O\* | fracción hipóxica | **perímetro ∂Λ** | asim J tangente | complejos | Θ |
|---|---|---|---|---|---|
| 0.00 | 0.00 | **0** | 0 | 0 | 0 |
| 0.15 | 0.04 | 2 | 1.2·10⁻¹ | 6 | 4.8·10⁻² |
| 0.30 | 0.04 | 2 | 8.3·10⁻² | 2 | 7.3·10⁻³ |
| 0.50 | 0.20 | 8 | 1.1·10⁻¹ | 4 | 3.8·10⁻² |
| 0.70 | 0.28 | 9 | 1.1·10⁻¹ | 6 | 3.0·10⁻² |
| 0.85 | 0.36 | 9 | 8.7·10⁻² | 4 | 7.6·10⁻³ |
| 1.00 | 1.00 | **0** | 6.8·10⁻³ | 0 | 0 |

**Los dos extremos tienen perímetro cero y los dos dan Θ = 0.** En medio, en
cuanto el perímetro deja de ser nulo, la asimetría salta un orden de magnitud y
se queda ahí: no gradúa con el tamaño de la interfaz, se enciende con su
existencia.

Y nótese que la **fracción** hipóxica no sirve como coordenada: 0.04 y 1.00 son
ambos valores pequeños de desorden aparente y dan resultados opuestos. El
perímetro los separa. Esto confirma la predicción de §5.4 pero corrige la
cantidad: no es cuánta hipoxia hay, es **cuánta frontera tiene**.

### 12.5 Enunciado final

> La adaptación vascular pierde la estructura variacional cuando el conjunto
> hipóxico adquiere frontera interior. La colocación sensor–actuador
> (Λ ∈ {0, I}, demostrado equivalente a que Λ sea espectral para el laplaciano
> tisular) elimina la fuente dominante de asimetría pero no toda, porque el
> operador vascular S′ tampoco es simétrico; el residuo es un orden de magnitud
> menor y el espectro es real sólo cuando cae por debajo de las brechas. El
> orden-parámetro no es b₁ ni la fracción hipóxica: es el **perímetro de ∂Λ**.

Es contrastable en histología de rutina: el perímetro del área positiva a
pimonidazol, normalizado, debe predecir el grado de desorden vascular mejor que
la fracción hipóxica y mejor que cualquier descriptor topológico de la red.


---

## 13. El criterio de positividad real: el que sí funciona

La positividad real no da espectro real —eso era pedirle lo que no promete— pero
da algo más útil para la pregunta del borrador: **estabilidad garantizada a
cualquier ganancia**, con certificado. Implementado en `NoriaModel.passivity`,
medido en `run_passivity.py`.

### 13.1 El criterio

Escribimos el jacobiano como J = J_s − λ·K, con J_s el brazo de cizalla
(gradiente proyectado) y K = M_tis·S′ el lazo tisular. Tomando
**P = diag(ℓ/η)**, la inversa de la métrica del flujo gradiente:

> S := sym(P·J_s) ≺ 0  (el lazo abierto es estable)
> Q := sym(P·K)
>
> Si **Q ⪰ 0**, el lazo es **pasivo** y V = xᵀPx es función de Liapunov para
> **todo λ > 0**: no puede haber Hopf a ninguna ganancia.
> Si no, la garantía se pierde en **λ\* = 1/μ_max**, con μ_max el mayor
> autovalor generalizado del par (Q, −S).

λ\* es una cota inferior rigurosa de la ganancia crítica. Dos ventajas sobre Θ:
no tiene denominador que se anule cerca de la bifurcación, y **tiene unidades de
ganancia**, así que la distancia al régimen oscilatorio se mide sobre el mando
físico y no sobre un factor inventado a mano.

### 13.2 Lo que mide

Barrido de la interfaz hipóxica, λ fijado a 2× la escala de equilibrio de cada
celda:

| q | hipox | **perím ∂Λ** | λ_min(Q) | λ | **λ\*** | λ\*/λ | cplx | Θ | Re_max |
|---|---|---|---|---|---|---|---|---|---|
| 0.00 | 0.00 | **0** | — | — | **∞** | ∞ | 0 | 0 | — |
| 0.15 | 0.04 | 2 | −2.1·10⁻³ | 164 | 20.1 | 0.12 | 6 | 4.8·10⁻² | −1.0·10⁻¹ |
| 0.50 | 0.20 | 8 | −7.9·10⁻³ | 38.5 | 6.24 | 0.16 | 4 | 3.8·10⁻² | −2.8·10⁻² |
| 0.85 | 0.36 | 9 | −1.5·10⁻² | 18.5 | 4.12 | 0.22 | 4 | 7.6·10⁻³ | −2.1·10⁻² |
| 1.00 | 1.00 | **0** | −1.1·10⁻¹ | 0.795 | **∞** | ∞ | 0 | 0 | −1.6·10⁻³ |

> En las dos filas de perímetro cero, μ_max ≤ 0 y λ\* = ∞: ninguna ganancia
> puede desestabilizar el punto fijo, con certificado de Liapunov explícito. En
> cuanto el perímetro deja de ser nulo, λ\* se vuelve finito.

**Atención: esto NO resiste el cambio de tamaño.** Ver §14.3. En n = 36 con
∂Λ = ∅ sale λ\* = 4.62, finito. La implicación «perímetro 0 ⟹ estabilidad
incondicional» vale en la red de 25 nodos donde se midió y no en la de 36. Queda
retirada como enunciado general; lo que sobrevive es λ\* como herramienta.

Nótese la fila q = 1.00: λ_min(Q) = −0.105, el test ingenuo de pasividad falla,
y sin embargo λ\* = ∞. Es decir, **λ_min(Q) < 0 no basta para perder la
garantía**; hay que resolver el problema generalizado. Es otra instancia de lo
mismo que venimos viendo: las normas y los mínimos sueltos engañan, el problema
espectral correcto no.

### 13.3 Lo que NO mide, y conviene decirlo

* **λ\* es conservador.** Re_max sigue siendo negativo en todas las celdas, es
  decir el sistema es de hecho estable aunque λ supere λ\* por un factor 5 a 8.
  El criterio da una cota suficiente, no la ganancia crítica real.
* **El margen adimensional λ\*/λ no gradúa con el perímetro** (0.12, 0.16, 0.22
  para perímetros 2, 8, 9): la dependencia va en el sentido contrario al que
  esperaba. Lo que es nítido es el hecho binario perímetro = 0 ⟺ λ\* = ∞, no una
  ley de escala. No la reporto como tal.
* Y sigue sin decir nada sobre la **realidad** del espectro: Θ > 0 convive con
  estabilidad garantizada. Eso no es un fallo del criterio: es la situación que
  el borrador llamaba «Θ es dinámicamente mudo», ahora cuantificada.

### 13.4 Qué sustituye a qué

| pregunta | herramienta correcta |
|---|---|
| ¿hay potencial? | Θ (invariante, pero mal condicionado cerca de la bifurcación) |
| ¿puede oscilar a alguna ganancia? | **λ\*** (positividad real, con certificado) |
| ¿cuánto se aparta de ser variacional, globalmente? | descomposición de fuerzas / cuasipotencial (`LITERATURA.md` §5) |
| ¿qué lo enciende? | perímetro de ∂Λ |

El enunciado que cierra el programa:

> La vasculatura con tejido sin interfaz hipóxica —perfundido por completo o
> isquémico por completo— es **incondicionalmente estable**: ninguna ganancia
> angiogénica la hace oscilar, y hay certificado. La aparición de una frontera
> hipóxica interior es lo que abre la posibilidad, y λ\* mide cuánto margen
> queda.

Es la versión rigurosa del «factor 2.5» del borrador, que allí salía de escalar
a mano un término de la linealización y que su propio autor declaraba no ser un
mando físico. λ\* sí lo es.


---

## 14. Auditoría del propio código y de la metodología

`selfaudit.py`. Lo que se comprueba y lo que sale.

### 14.1 Lo que está bien

**J es afín en λ** a precisión de máquina (error 2.4·10⁻¹⁶ a λ = 2, 4.6·10⁻¹⁶ a
λ = 3). `passivity` lo supone al calcular K = (J_s − J)/λ, y la suposición es
correcta: dr es afín en λ, el denominador del multiplicador no depende de λ,
luego μ es afín y J también. El criterio de §13 está bien fundado.

**El caché no contamina.** `passivity` copia el `__dict__` para construir el
brazo de cizalla; tocando antes el caché de operadores de Green sale λ\* = 64.71
idéntico. No hay fuga de estado.

**Las celdas del barrido de interfaz sí convergen.** Apretando la tolerancia
hasta 10⁻⁵, kkt baja a 2·10⁻⁶ con `trustworthy = True`, y Θ y el número de
complejos **no cambian** (4.77·10⁻², 6 complejos, idénticos). El resultado no
dependía de la convergencia. Pero —y esto es un defecto de método— las tablas
publicadas en §12.4 y §13.2 se generaron con la tolerancia más floja y kkt entre
10⁻⁵ y 4·10⁻⁵, **por encima de mi propio umbral de fiabilidad**. Hay que
regenerarlas.

### 14.2 Lo que falta, por orden de gravedad

1. **Todo está hecho en redes de 25 a 49 nodos.** 120 a 208 aristas. No hay un
   solo análisis de tamaño finito en todo el trabajo. Para un problema donde el
   propio paper B demuestra que el exponente de colapso **deriva con n** (de
   0.555 a 0.675 entre n = 8 y 64), eso no es un detalle.
2. **No hay réplica.** Casi todos los números salen de una realización, una
   semilla, un b. Y cuando probé dos semillas, dieron resultados **idénticos a
   todas las cifras** (λ\* = 6.24, perímetro 8, Θ = 3.83·10⁻² para sd = 0 y 1),
   lo que significa que mis semillas no exploran cuencas distintas: no tengo
   evidencia ninguna sobre la multiplicidad de puntos fijos que el paper B
   garantiza que existe.
3. **No hay implementación independiente.** El jacobiano analítico está validado
   contra diferencias finitas del mismo código. Si `state()` tiene un sesgo,
   ambos lo heredan.
4. **Los números de la documentación no se verifican solos.** No hay test de
   regresión: si un cambio mueve un resultado, nada avisa.
5. **El umbral `trustworthy < 10⁻⁵` es arbitrario.** No está calibrado contra
   nada; debería fijarse a partir de cuánto se mueve Θ al apretar el paso.
6. **`audit.py` usa un generador aleatorio de módulo** consumido en orden, así
   que los resultados dependen del orden de llamada de las pruebas.
7. Sin test unitario de `b1` (union-find) ni de `host_path`. `minimize_D`
   modifica `self.dead` como efecto lateral.

### 14.3 Y el defecto grave: el resultado central no resiste el tamaño

| n | semilla | b | caso | perím | kkt | λ\* | cplx | Θ |
|---|---|---|---|---|---|---|---|---|
| 25 | 0 | 1.6 | Λ = I | 0 | 3.7·10⁻⁶ | **∞** | 0 | 0 |
| 25 | 0 | 1.6 | propio | 8 | 4.4·10⁻⁶ | 6.24 | 4 | 3.8·10⁻² |
| 25 | 1 | 1.6 | Λ = I | 0 | 1.7·10⁻⁶ | **∞** | 0 | 0 |
| 25 | 1 | 1.6 | propio | 8 | 1.9·10⁻⁶ | 6.24 | 4 | 3.8·10⁻² |
| **36** | 0 | 1.6 | **Λ = I** | **0** | 4.2·10⁻⁶ | **4.62** | 0 | 0 |
| **36** | 0 | 1.6 | propio | 4 | 3.8·10⁻⁶ | **5.42** | 2 | 2.2·10⁻² |
| 25 | 0 | 2.4 | Λ = I | 0 | 3.2·10⁻⁶ | ∞ | **2** | 1.1·10⁻³ |

Dos fallos:

* **En n = 36 con perímetro cero, λ\* = 4.62, finito.** La estabilidad
  incondicional de §13.2 no sobrevive al cambio de tamaño.
* **El orden se invierte:** a n = 36, λ\* es *mayor* con interfaz (5.42) que sin
  ella (4.62). Si el perímetro fuese el control, debería ser al revés.

> El resultado de §13.2 vale en la red de 25 nodos donde se midió, y no en la de
> 36. Queda **retirado como enunciado general.** Lo que sobrevive es λ\* como
> herramienta bien fundada, no la conclusión que saqué con ella.

### 14.4 Qué hay que hacer antes de escribir nada

1. Barrido de tamaño n = 25, 36, 49, 64, 100, 144 del par (perímetro, λ\*),
   con 8 semillas y 3 valores de b. Es el primer trabajo del cluster y debe
   hacerse **antes** que el barrido (b, λ), no después.
2. Multistart real: inicializaciones estructuralmente distintas (uniforme,
   estrella, árbol, Dirichlet), como el protocolo del paper B, para probar
   cuencas y no repetir la misma.
3. Reimplementar `state()` de forma independiente —otra formulación de
   Kirchhoff, pseudoinversa en vez de sistema reducido— y comparar.
4. Test de regresión que fije los números citados en la documentación.
5. Calibrar el umbral de `trustworthy` midiendo la sensibilidad de Θ al paso.


---

## 15. Auditoría 2: las decisiones de modelado

La auditoría anterior (§14) revisó el código. Ésta revisa el **modelo**, que es
donde estaban los problemas serios. `audit2.py`.

### 15.1 La longitud de difusión está en unidades de RED, no de dominio

Los operadores tisulares son (kI + D_O·L)⁻¹ y (I + D_m·L)⁻¹ con **L el
laplaciano no pesado del enrejado**. La longitud de difusión resultante,
√(D_O/k_cons), está en **pasos de red**: al crecer el enrejado con D_O fijo, la
escala de difusión se encoge respecto al dominio. Con D_O = 1 pasa de 0.20 a
0.14 del lado del dominio entre nx = 5 y 7.

Eso **confunde cualquier barrido de tamaño**, incluido el que recomendé en §14.4.
Y no es sólo esto: el número de realizaciones del ensemble es M = N−1, así que la
carga fluctuante también cambia de carácter con el tamaño (M = 24, 35, 48).

Lo comprobé escalando D ∝ n² para fijar la longitud de difusión relativa:

| nx | D_O | ℓ_dif/L | perím | λ\* |
|---|---|---|---|---|
| 5 | 1.00 | 0.200 | 0 | **∞** |
| 6 | 1.00 | 0.167 | 0 | 4.62 |
| 7 | 1.00 | 0.143 | 0 | 2.40 |
| 5 | 1.00 | 0.200 | 0 | **∞** |
| 6 | 1.44 | 0.200 | 0 | 5.47 |
| 7 | 1.96 | 0.200 | 0 | 2.79 |

**El escalado no rescata el resultado.** Con la longitud de difusión fija
relativa al dominio, λ\* sigue cayendo: ∞ → 5.47 → 2.79. Es decir, la
estabilidad incondicional de §13.2 era un artefacto de sistema pequeño y no del
confundido de difusión. Peor: λ\* decrece monótonamente con n, lo que sugiere
**λ\* → 0 en el límite termodinámico**, y entonces el certificado no sirve para
nada en una red grande. Hay que comprobarlo antes de usar λ\* para nada.

### 15.2 El «tejido» es casi todo borde

| nx | N | nodos de borde | % |
|---|---|---|---|
| 5 | 25 | 16 | **64.0** |
| 6 | 36 | 20 | 55.6 |
| 7 | 49 | 24 | 49.0 |
| 12 | 144 | 44 | 30.6 |
| 16 | 256 | 60 | 23.4 |

En las redes donde medí todo, **entre la mitad y dos tercios de los nodos son
borde**. No hay volumen. Para un trabajo cuya tesis es que lo que importa es una
**interfaz dentro del tejido**, medirla en un sistema que es casi todo interfaz
externa es un error de diseño elemental. Nada por debajo de nx = 12 debería
haberse usado para hablar de interfaces, y ahí el borde todavía es el 31 %.

### 15.3 La fracción hipóxica es un INPUT, no un resultado

O\* se fija como un cuantil del propio campo O del estado de referencia. Lo pedido
es lo obtenido:

| cuantil pedido | fracción hipóxica obtenida |
|---|---|
| 0.20 | 0.19 |
| 0.50 | 0.50 |
| 0.80 | 0.78 |

Lo hice para evitar el artefacto de calibración cruzada de §8.2 del borrador, y
en eso funciona. Pero tiene un precio que no declaré: **el tamaño del conjunto
hipóxico es una variable de diseño, no una predicción del modelo.** Cuando
después afirmo que «la interfaz hipóxica controla Θ», estoy correlacionando Θ
con algo que yo mismo impuse. No es circular del todo —Θ podría no haber
respondido— pero está lejos de ser una observación limpia.

Lo correcto sería fijar O\* como un parámetro **fisiológico** (una presión
parcial de oxígeno umbral, la misma en todas las celdas) y dejar que la fracción
hipóxica salga de la red. Entonces la hipoxia sería resultado y el contraste
tendría el valor que le atribuí.

### 15.4 El modelo nunca ha sido calibrado contra nada

κ_c, D_O, k_cons, D_m, O\*, β, η: siete parámetros, ninguno identificado a
partir de datos. Todas las cifras del trabajo están en unidades arbitrarias, y
no hay análisis de sensibilidad a ninguno de ellos salvo a λ y b. Para un modelo
que aspira a predecir un observable histológico, eso es el agujero de fondo.

### 15.5 Qué significa todo esto

Las tres auditorías juntas dejan esto:

**Sólido:** el jacobiano analítico, el Lema del árbol, los Teoremas 1 y 2, las
leyes de Murray y x = 2 + b, la invariancia de Θ, la conmutación de los
operadores tisulares, la afinidad de J en λ y la construcción de λ\*.

**Refutado por mí mismo:** la compuerta topológica (§11), la hipótesis de la
demanda fluctuante (§11.1), la implicación Λ = I ⟹ espectro real (§12.3), y la
estabilidad incondicional a perímetro cero (§14.3, §15.1).

**Sin valor hasta rehacerlo:** todo lo cuantitativo medido por debajo de
nx = 12, que es casi todo lo que hay en estos documentos.

El orden de trabajo correcto no es el barrido (b, λ) ni siquiera el barrido de
tamaño: es **primero** fijar O\* como parámetro físico en vez de cuantil,
**segundo** decidir cómo escalan D_O y D_m con el tamaño y justificarlo,
**tercero** repetir todo a nx ≥ 12 con multistart real, y sólo **entonces**
mirar si queda algún resultado.


---

## 16. Las correcciones aplicadas

`run_design.py` implementa el protocolo corregido. Lo que cambia y qué se ve al
cambiarlo.

### 16.1 O\* pasa a ser un parámetro físico

Antes: O\* = cuantil q del campo O del estado de referencia ⇒ la fracción
hipóxica era un input (pedías 0.20, obtenías 0.19).
Ahora: O\* = `O_frac` × O_max del estado **sano**, fijado una vez y usado en
todas las celdas; **la fracción hipóxica es una salida**. Se barre `O_frac`,
que es un umbral de presión parcial, y se mide qué hipoxia resulta.

Efecto inmediato y desagradable: la ventana útil es estrecha. Con
O_frac = 0.5 no hay nada hipóxico y con 1.5 lo está todo, porque el campo O en
estos enrejados tiene un rango menor que un factor dos. La hipoxia parcial, que
antes se imponía a voluntad, aquí hay que buscarla.

### 16.2 La difusión se especifica en unidades de dominio

`Net.diffusion(ld_rel, lm_rel)` devuelve D_O y D_m a partir de longitudes de
difusión expresadas como fracción del lado del dominio, y las recalcula a cada
tamaño. Sin esto, un barrido de tamaño con D fijo cambia la física mientras
crees que cambias sólo n (§15.1).

### 16.3 Interfaz medida sólo en el interior, y nx ≥ 12

`NoriaModel.hypoxic(k, interior_only=True)` mide fracción y perímetro
descartando los nodos de borde, y devuelve además un perímetro adimensional
(aristas de corte sobre aristas disponibles). `run_design.py` rechaza nx < 12
salvo `--allow-small`.

### 16.4 Multistart real, y lo que revela

Antes dos semillas daban resultados idénticos a todas las cifras: eran ruido
sobre el mismo arranque. Ahora los arranques son estructuralmente distintos
(uniforme, árbol de caminos mínimos, árbol generador mínimo, Dirichlet).

> Dispersión de la disipación entre arranques: **0.413**, es decir un 41 %.

Eso es la no convexidad del paper B apareciendo por fin en nuestras propias
cifras. Todo resultado anterior que citaba «una semilla» estaba midiendo un
mínimo local sin saberlo, y la dispersión real entre cuencas es del orden del
40 %, no del 1 %.

### 16.5 Y un hallazgo nuevo que complica más la historia

Barrido de O\* a λ = 2·λ_eq, nx = 8, midiendo sólo el interior:

| O\*/O_max | hipox interior | perím interior | b₁ | kkt | fiable | cplx | Θ | λ\* |
|---|---|---|---|---|---|---|---|---|
| 0.70 | 0.00 | 0 | 0 | 2.2·10⁻¹ | **no** | 2 | 2.0·10⁻¹ | — |
| 0.90 | **0.00** | **0** | 12 | 1.5·10⁻⁶ | sí | **2** | **2.1·10⁻²** | 3.31 |

> **Θ = 2.1·10⁻² con cero nodos hipóxicos en el interior y perímetro interior
> cero**, en un punto fijo convergido.

La hipoxia está **toda en el borde del dominio**, y aun así mueve la dinámica:
el morfógeno lo emite el borde y lo leen vasos interiores. Es decir, en estos
tamaños la «interfaz» que gobierna el resultado es la **frontera externa del
dominio**, no una interfaz interna del tejido. Es la refutación más limpia de la
hipótesis del perímetro, y sólo aparece al medir interior y borde por separado,
cosa que no hacía hasta ahora.

Consecuencia: el problema de tamaño de §15.2 es peor de lo que estimé. No basta
con que el borde sea minoría; hace falta que el campo de morfógeno generado en
el borde no alcance a la región donde se mide. Con ld_rel = 0.2 y lm_rel = 0.3,
el morfógeno del borde cruza **un tercio del dominio**.

### 16.6 Decisión de contorno: periódico en la transversal

De las tres opciones (bajar lm_rel, contorno periódico, dominio mucho mayor), la
que resuelve el problema sin falsear la física es cerrar la **dirección
transversal**: quedan sólo dos bordes, la entrada arterial y la salida, que es
lo que un corte de tejido perfundido tiene de verdad. Las otras dos no eliminan
el artefacto, sólo lo diluyen.

Implementado como `Net(..., periodic_y=True)`, con convención de imagen mínima
para las longitudes. Es ahora el **valor por defecto** de `run_design.py`
(`--open-boundary` recupera el abierto). Requiere ny par, por la paridad del
desplazamiento de fila al cerrar el cilindro.

| nx = 12 | N | E | fracción de borde | grados | longitudes |
|---|---|---|---|---|---|
| abierto | 144 | 385 | 0.31 | 2,3,4,5,6 | todas 1.000 |
| **periódico** | 144 | **408** | **0.17** | **3,5,6** | todas 1.000 |

El borde baja de 31 % a 17 %, y el interior pasa a ser homogéneo de grado 6.

### 16.7 Primera corrida con todo corregido

nx = 12, periódico, O\*/O_max = 0.9 físico, lm_rel = 0.15, b = 1.6:

* estado sano de referencia **convergido** (kkt 4.3·10⁻⁶), b₁ = 138;
* **dispersión del 35.5 %** entre tres arranques estructuralmente distintos;
* a λ = 2·λ_eq: fracción hipóxica interior **0.01**, perímetro interior **3**,
  perímetro adimensional 0.009.

Es decir, por primera vez hay **parches hipóxicos interiores pequeños y
genuinos** en vez de hipoxia de borde o hipoxia saturada. Ése es el régimen en
el que la hipótesis de la interfaz se puede contrastar de verdad.

La celda con λ > 0 **no converge** con 4000 pasos (kkt 6.4·10⁻³, `trustworthy`
en falso) y por tanto no reporto su Θ. A este tamaño hacen falta las ~200 000
iteraciones del valor por defecto, que son minutos por celda y horas por
barrido: trabajo de cluster, no de sesión.

### 16.8 El barrido que hay que correr, y en qué orden

`run_local.py design` es ahora el primer conjunto de trabajos, por delante de
`theta`, `reconcile` y `cooption`:

```bash
python run_local.py design --workers 26 --threads 2 \
    --sizes 12 16 20 24 --o-fracs 0.8 0.9 1.0 1.1 --seeds 4
```

64 celdas, cada una con cuatro valores de λ y siete arranques estructurales.
Barre **tamaño** y **umbral físico de oxígeno**, que son las dos variables que
las auditorías señalaron como no controladas, y deja la fracción hipóxica, el
perímetro y Θ como salidas. Hasta que eso esté, ningún número de estos
documentos por debajo de nx = 12 debe citarse.

### 16.6 Estado

El protocolo está corregido y el código lo implementa. **No he vuelto a medir
nada con él**, porque hacerlo bien exige nx ≥ 12 con multistart, que son horas en
el cluster y no minutos aquí. Lo que sí ha hecho el protocolo corregido, en las
dos pruebas de humo que caben, es tumbar otra hipótesis más (§16.5) y destapar
una dispersión entre cuencas del 41 % que antes no veía.


---

## 17. Un confundido en la normalización de λ

Durante todo el proyecto he dado λ en múltiplos de
λ_eq = mediana(cizalla) / mediana(|m|). En el régimen físicamente interesante
eso se rompe: cuando la hipoxia es un parche pequeño, la **mediana** de |m| es
casi cero y λ_eq explota.

| O\*/O_max | hipox | med\|m\| | max\|m\| | λ_eq(mediana) | λ_eq(máximo) |
|---|---|---|---|---|---|
| 0.85 | 0.236 | 1.4·10⁻⁴ | 1.1·10⁻³ | **52.9** | 6.63 |
| 0.90 | 0.417 | 5.2·10⁻⁴ | 2.0·10⁻³ | 14.2 | 3.70 |
| 0.95 | 0.750 | 1.2·10⁻³ | 3.1·10⁻³ | 5.98 | 2.41 |
| 1.00 | 0.993 | 2.4·10⁻³ | 4.3·10⁻³ | **3.05** | 1.72 |

λ_eq varía un **factor 17** con O_frac, que es justamente la variable de
control: al barrer el umbral de oxígeno estaba barriendo la ganancia a la vez
sin saberlo. Con λ_eq disparado, las corridas aplicaban un empuje enorme, la red
podaba a b₁ ≈ 49 y **abolía la hipoxia** (0.8 %); los «parches interiores
pequeños» de §16.7 eran consecuencia de eso, no un régimen físico.

**Corrección:** λ se da en absoluto. `run_design.py` usa `--lams` y guarda las
escalas (cizalla_med, |m|_med, |m|_max, ambos λ_eq) sólo como diagnóstico.

## 18. Primeras celdas limpias (nx = 12, periódico, O\* físico, λ absoluto)

Todas convergidas y con `trustworthy` en verdadero. Tabla completa en
`resultados/design_n12.tsv`.

| λ | O\*/O_max | hipox | perím | b₁ | kkt | cplx | Θ | λ\* |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.90 | 0.300 | 50 | 138 | 2.1·10⁻⁷ | **0** | **0** | **∞** |
| 2 | 0.85 | 0.067 | 15 | 136 | 7.4·10⁻⁸ | 6 | 1.26·10⁻² | 2.28 |
| 2 | 0.90 | 0.108 | 17 | 123 | 2.3·10⁻⁷ | 14 | 9.66·10⁻³ | 0.172 |
| 2 | 0.95 | 0.125 | 19 | 119 | 5.3·10⁻⁷ | 10 | 5.27·10⁻³ | 0.251 |
| 2 | 1.00 | 0.142 | 23 | 113 | 2.0·10⁻⁷ | 8 | 2.87·10⁻³ | 0.292 |

**El control a λ = 0 es limpio:** Θ = 0 exacto, cero complejos, λ\* = ∞, y eso
con un perímetro hipóxico de 50, el mayor de toda la tabla. La estructura
variacional del régimen recíproco se sostiene a tamaño y diseño correctos.

**Y la hipótesis de la interfaz sale con el signo cambiado.** Al crecer el
perímetro de 15 a 23, Θ **baja** de 1.26·10⁻² a 2.87·10⁻³, monótonamente. La
fila λ = 0 lo remata: perímetro 50, el más grande, y Θ = 0.

La lectura que cuadra con las cinco filas: **el perímetro no es causa, es
consecuencia**. λ es el único motor; la red responde al morfógeno reparando la
hipoxia, de modo que al encender λ el perímetro cae de 50 a 15–23. Dentro de la
serie λ = 2, las celdas con O\* más exigente conservan más interfaz **porque la
red la repara peor**, y a la vez tienen menos bucles (b₁ de 136 a 113) y menos
Θ. Interfaz y Θ anticorrelacionan porque ambas siguen a cuánto ha podido
remodelar la red, no porque una cause la otra.

**No atribuyo.** Con cinco celdas, una semilla y un solo λ distinto de cero,
Θ, b₁, la hipoxia y el perímetro covarían todos. Lo único establecido es: (i) el
control λ = 0 da Θ = 0 con la mayor interfaz de la tabla, lo que **refuta la
hipótesis del perímetro en su forma causal**; (ii) con λ > 0 hay Θ > 0 robusto y
convergido en un sistema de tamaño aceptable.

Lo que falta para atribuir: barrer λ a O\* fijo (separa el motor del efecto),
replicar en semillas, y subir a nx = 16, 20, 24. Es `run_local.py design`.

## 19. El barrido de λ a O\* fijo: el motor identificado

nx = 12, periódico, O\*/O_max = 0.90, todas convergidas y fiables:

| λ | hipox | perím | b₁ | kkt | cplx | Θ | λ\* | λ\*/λ |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.300 | 50 | 138 | 2.1·10⁻⁷ | 0 | **0** | ∞ | ∞ |
| 0.5 | 0.275 | 50 | 138 | 3.1·10⁻⁷ | 2 | 1.33·10⁻⁴ | 4.23 | **8.5** |
| 1 | 0.217 | 47 | 136 | 2.3·10⁻⁹ | 10 | 3.68·10⁻³ | 2.62 | **2.6** |
| 2 | 0.108 | 17 | 123 | 2.3·10⁻⁷ | 14 | 9.66·10⁻³ | 0.172 | **0.09** |
| 5 | 0.050 | 11 | 102 | 1.8·10⁻⁶ | 14 | 1.16·10⁻² | — | — |

Cuatro series monótonas y limpias, con la variable de control aislada:

* **Θ sube con λ**: 0 → 1.3·10⁻⁴ → 3.7·10⁻³ → 9.7·10⁻³ → 1.16·10⁻². El umbral
  está entre λ = 0 y 0.5, y Θ satura por encima de λ = 2.
* **El perímetro BAJA con λ**: 50 → 50 → 47 → 17 → 11. La red repara la hipoxia
  cuanto más fuerte es el empuje angiogénico.
* **b₁ baja**: 138 → 138 → 136 → 123 → 102.

> Con O\* fijo, Θ y el perímetro de la interfaz se mueven en **sentidos
> opuestos**. Es el mismo signo que en el barrido de O\* de §18, obtenido ahora
> por el camino complementario. La hipótesis del perímetro queda **refutada en
> las dos direcciones**: no es causa de Θ, es un efecto colateral del mismo
> motor, λ, que la reduce mientras aumenta Θ.

El motor es λ, y punto. Interfaz, bucles e hipoxia son todos salidas que
decrecen con él.

### 19.1 El certificado de pasividad se pierde donde Θ despega

λ\*/λ cruza 1 entre λ = 1 (2.6) y λ = 2 (0.09), que es exactamente donde Θ pasa
de 3.7·10⁻³ a 9.7·10⁻³ y el número de complejos se estabiliza en 14. El
certificado de Liapunov se pierde justo cuando la no reciprocidad deja de ser
marginal. No afirmo que sea causal con cinco puntos, pero es la primera vez que
dos diagnósticos independientes —uno espectral, otro de pasividad— señalan el
mismo valor de un mando físico.

A λ = 5, λ\* sale indefinido porque sym(P·J_s) deja de ser definida negativa: el
propio brazo de cizalla ya no es estable en esa métrica. El criterio de §13
**no es aplicable** ahí, y conviene decirlo en vez de reportar un número.

### 19.2 Lo que esto deja para el borrador

El λ ≈ 1–2 de esta tabla es el candidato a sustituir al «factor 2.5» de §5.2.2
del borrador, con tres diferencias: está sobre un mando físico del modelo y no
sobre un factor de escalado inventado; sale de dos diagnósticos independientes;
y viene con un punto fijo convergido a 10⁻⁹–10⁻⁶ detrás de cada celda.


---

## 20. Escalado con el tamaño: la señal se debilita

Mismo punto de operación (O\*/O_max = 0.90, λ = 2, periódico, b = 1.6), dos
tamaños, ambos convergidos:

| nx | N | E | hipox | perím | b₁ | kkt | cplx | máx\|Im μ\| | máx\|Re μ\| | Θ |
|---|---|---|---|---|---|---|---|---|---|---|
| 12 | 144 | 408 | 0.108 | 17 | 123 | 2.1·10⁻⁶ | 14 | 6.28·10⁻⁴ | 6.50·10⁻² | 9.66·10⁻³ |
| 16 | 256 | 736 | 0.103 | 23 | 229 | 4.1·10⁻⁶ | 10 | **1.64·10⁻⁴** | 4.11·10⁻² | **3.99·10⁻³** |

La fracción hipóxica es la misma (0.108 frente a 0.103), así que no es un efecto
de hipoxia. Y la caída **no es un artefacto de normalización**: separando
numerador y denominador, máx\|Im\| cae un factor 3.8 mientras máx\|Re\| cae sólo
1.6. Es decir, **la parte no recíproca del espectro se debilita más deprisa que
la disipativa al crecer el sistema**.

Ajustando a una potencia con sólo dos puntos (que es poco, y lo digo):
máx\|Im\| ~ N^(−2.3), máx\|Re\| ~ N^(−0.8), Θ ~ N^(−1.5).

> Si esa tendencia se mantiene, **Θ → 0 en el límite termodinámico** y la fase
> no recíproca es un fenómeno de tamaño finito. Es la misma dirección en la que
> iba λ\* (∞ → 4.62 → 2.40 en §15.1), ahora en el diagnóstico espectral.

**Esto es lo más importante que falta por decidir**, por delante del barrido de
λ o de O\*: si la señal se extingue con el tamaño, no hay fenómeno físico que
contar, por mucho que cada celda esté bien convergida. Dos puntos no son una
tendencia; hacen falta nx = 20 y 24, que en una máquina de un núcleo no caben
(el coste por paso crece como N³) y en el cluster son horas.

Y conviene anticipar las dos salidas:

* **Si Θ se estabiliza** por encima de nx = 20, hay un régimen no recíproco
  genuino y el trabajo tiene objeto.
* **Si sigue cayendo como N^(−1.5)**, la conclusión honesta es que la no
  reciprocidad de este modelo es un efecto de red pequeña, y hay que decirlo en
  el artículo en lugar de barrer más parámetros en redes de 144 nodos.


---

## 21. Escalado con el tamaño, con tres puntos y métricas extensivas

El tercer tamaño desmiente la extrapolación de §20, y conviene dejar constancia:
el ajuste Θ ~ N^(−1.5) salía de dos puntos y **no sobrevive al tercero**. Es
exactamente el error contra el que advertí al presentarlo.

O\*/O_max = 0.90, λ = 2, periódico, b = 1.6, las tres convergidas:

| nx | N | modos | cplx | frac cplx | Σ\|Im\| | Σ\|Im\|/n | máx\|Im\| | máx\|Re\| | Θ |
|---|---|---|---|---|---|---|---|---|---|
| 12 | 144 | 265 | 14 | 0.053 | 1.63·10⁻³ | 6.15·10⁻⁶ | 6.28·10⁻⁴ | 6.50·10⁻² | 9.66·10⁻³ |
| 16 | 256 | 483 | 10 | 0.021 | 6.66·10⁻⁴ | 1.38·10⁻⁶ | 1.64·10⁻⁴ | 4.11·10⁻² | 3.99·10⁻³ |
| 20 | 400 | 793 | **32** | 0.040 | 7.87·10⁻⁴ | 9.92·10⁻⁷ | **1.50·10⁻⁴** | 2.79·10⁻² | 5.38·10⁻³ |

Lo que se ve con el numerador y el denominador separados:

* **máx\|Im\| cae y luego se aplana**: 6.28·10⁻⁴ → 1.64·10⁻⁴ → 1.50·10⁻⁴. El
  último paso es sólo un −9 %.
* **máx\|Re\| sigue cayendo**: 6.50 → 4.11 → 2.79 (·10⁻²), un −32 % en el último
  paso.
* Por eso Θ **repunta** en nx = 20: el numerador se estabiliza mientras el
  denominador sigue encogiendo.

Si eso se mantiene, Θ no se extingue: **crece** asintóticamente. Pero son tres
puntos y el paso 16 → 20 es corto; no lo afirmo.

Las métricas extensivas no ayudan tanto como esperaba: la fracción de modos
complejos va 0.053 → 0.021 → 0.040, sin tendencia, y Σ\|Im\|/n decae de forma
monótona. El único indicador con comportamiento limpio es **máx\|Im\|**, que se
aplana. Sería el candidato a orden-parámetro del barrido de tamaño, por encima
de Θ.

## 22. λ\* era frágil, y ahora se sabe por qué

A nx = 16 y 20, λ\* salía indefinido porque sym(P·J_s) tenía **un** autovalor
positivo, de orden 10⁻⁶ — el tamaño del residuo de convergencia, no una
inestabilidad del lazo abierto. Se corrige deflactando el subespacio casi
neutro en vez de abandonar el criterio.

Pero al hacerlo apareció una fragilidad peor, y la mido antes de usarla:

| tolerancia de deflación | λ\* a nx = 12 / 16 / 20 |
|---|---|
| 10⁻³ · escala | 4.52 / 4.69 / 3.63 |
| 10⁻⁴ · escala | 4.52 / **0.189** / 3.63 |
| 10⁻⁵ · escala | **0.172 / 0.189 / 0.123** |
| 10⁻⁶ · escala | **0.172 / 0.189 / 0.123** |

λ\* oscila un factor 30 según cuántos modos casi neutros se deflacten. Con
tolerancias flojas el criterio deflacta modos **genuinamente disipativos** y
devuelve un margen optimista.

Pero converge: por debajo de 10⁻⁵ el resultado se estabiliza, y entonces

> **λ\* ≈ 0.12 – 0.19 en los tres tamaños**, con N de 144 a 400.

Es decir, el margen certificado de pasividad **no depende del tamaño**, contra lo
que sugería la serie ∞ → 4.62 → 2.40 de §15.1, que estaba contaminada por este
mismo problema. El valor por defecto pasa a ser 10⁻⁶ · escala, deflación mínima.

Consecuencia para §19.1: el cruce λ\*/λ = 1 entre λ = 1 y λ = 2 hay que
recalcularlo con la deflación mínima antes de apoyarse en él. Con λ\* ≈ 0.15
estable, el punto de operación λ = 2 está un factor 10–16 por encima del margen
certificado, a cualquier tamaño.


---

## 23. Tejido por elementos finitos: etapa uno

`src/fem_tissue.py`, opción `tissue="fem"`. Hasta aquí el tejido se discretizaba
con el laplaciano **no pesado del grafo de la propia red vascular**, lo que tiene
tres consecuencias ya documentadas (§15.1, §16.2): la longitud de difusión queda
en pasos de red y no en unidades del dominio; la constante que relaciona el
laplaciano del grafo con −∇² depende de la geometría del enrejado y nunca se
fijó; y el tejido no tiene geometría propia, hereda la de los vasos.

Con P1 sobre los triángulos del enrejado las ecuaciones tisulares pasan a su
forma débil:

> oxígeno: (k_cons M + D_O K) O = A_ne s
> morfógeno: (M + D_m K) m_nodal = **M** h

`A_ne s` ya es un vector de carga: una fuente de línea uniforme sobre un
segmento reparte S_e/2 a cada extremo, que es exactamente la integral de las
funciones P1. La lectura `A_en` es la interpolación P1 en el punto medio. El
único cambio estructural en toda la cadena es la **M a la derecha del
morfógeno**, porque h es un campo y no una carga.

### 23.1 Verificación (C15)

| cantidad | abierto | periódico |
|---|---|---|
| K·1 (las constantes están en el núcleo) | 6.7·10⁻¹⁶ | 6.7·10⁻¹⁶ |
| Σ M − área del dominio | 3.6·10⁻¹⁴ | 6.4·10⁻¹⁴ |
| prueba de parche (fuente constante ⇒ O = f/k) | 5.6·10⁻¹⁶ | 4.4·10⁻¹⁶ |

El jacobiano analítico sigue siendo exacto con el tejido FEM: contra diferencias
finitas da 1.5·10⁻⁷ en el peor de los cuatro casos probados (λ = 1, λ = 5, coste
de pared, canal conducido), el mismo suelo que con el grafo.

### 23.2 Cuánto mejora, medido

Fuente puntual, y comparación con la función de Green exacta
K₀(r/ℓ)/(2πD) **ajustada de la misma forma en los tres casos**, de modo que el
sesgo del ajuste se cancela y lo que queda es error de discretización:

| nx | ℓ pedida | ℓ continuo | ℓ grafo | ℓ FEM | error grafo | error FEM |
|---|---|---|---|---|---|---|
| 12 | 2.20 | 2.434 | 3.817 | 2.690 | **+56.8 %** | **+10.5 %** |
| 16 | 3.00 | 3.332 | 5.421 | 3.773 | +62.7 % | +13.2 % |
| 20 | 3.80 | 4.140 | 6.871 | 4.780 | +66.0 % | +15.4 % |
| 24 | 4.60 | 5.070 | 8.391 | 5.805 | +65.5 % | +14.5 % |

Dos cosas. El error cae de ~65 % a ~14 %, un factor 4.5. Y, lo que importa más
para el barrido de tamaño, **deja de derivar**: el grafo va de +57 % a +66 % con
n, el FEM se queda plano entre +10 % y +15 %.

### 23.3 Lo que esto dice de la etapa dos

El 10–15 % residual es discretización pura: con espaciado de malla 1 y
ℓ entre 2.2 y 4.6, hay sólo de 2 a 5 elementos por longitud de difusión. Para
bajar del 5 % harían falta ℓ ≳ 8 espaciados, es decir nx ≥ 41 con ld_rel = 0.2,
o una malla tisular **más fina que el enrejado vascular**.

Eso es exactamente lo que compra la etapa dos: desacoplar la malla de la red y
acoplar los vasos como fuentes de línea embebidas (el problema 1D–3D de
d'Angelo y Quarteroni). La etapa uno, además de arreglar las unidades, da la
medida de cuánto hace falta.

**Las corridas publicadas hasta ahora usan `tissue="graph"`**, que sigue siendo
el valor por defecto para no invalidar la serie existente. Antes de cerrar
cualquier número conviene repetir el barrido de tamaño con `--tissue fem`, ya
que es ahí donde el grafo derivaba.


## 24. Angiogenesis: el brote, y por que no prendia

`NoriaModel.sprout` y `NoriaModel.grow`, experimento `grow`.

Hasta aqui la muerte de aristas era absorbente **para siempre**, de modo que la
red solo podia adelgazar: la angiogenesis estaba estructuralmente excluida del
modelo, no por la fisica sino por esa regla, que yo mismo introduje para
arreglar el bug de las aristas zombi. Ocho secciones de este documento se
escribieron con ella puesta.

El protocolo nuevo es el de crecimiento por etapas del paper A (reabrir las
conexiones podadas en cada etapa) llevado al caso con brazo morfogenico:
relajar, brotar, relajar. La muerte sigue siendo absorbente **dentro** de una
relajacion, que es lo que hace falta para que el soporte se estabilice;
entre estadios, `sprout` puede revivirla.

Que arista brota: la muerta con mayor morfogeno m_e. No es un mando nuevo, es
el campo que el modelo ya calcula, y m_e esta definido en toda arista, viva o
no, porque es el campo tisular leido en su posicion. Con que calibre: una
fraccion de la mediana viva. El brote **no se impone**; se abre fino y la
dinamica decide si sobrevive.

### 24.1 RETRACTACION: el brote no prende, y mi diagnostico anterior estaba mal

Primero la retractacion. Hace dos turnos afirme que "mas de la mitad de las
aristas cerradas quieren reabrirse" y que por tanto "la fisica si admite
brotes, era mi regla la que los prohibia". **Esa medida era un artefacto del
multiplicador**, el mismo que documenta la seccion 14: la hice con un modelo de
kmin = 1e-14 y sin mascara de muerte, de modo que las aristas en el suelo
entraban en el denominador de mu, lo hundian a 0.0077 y dejaban f = dr > 0 casi
en todas partes. Con mu calculado como debe (brote declarado vivo, aristas
muertas fuera), la fraccion con f > 0 a calibre de siembra realista es 22 %,
no 55 %.

Es la tercera vez en este trabajo que el multiplicador secuestrado produce un
resultado convincente y falso, y las tres veces lo detecte solo al intentar
construir algo encima.

### 24.2 El resultado: la senal angiogenica apunta donde el brote no sobrevive

Con todo bien calculado, sobre un punto fijo a nx = 6, b = 1.6, lambda = 2, con
36 aristas cerradas y calibre de siembra 0.01 veces la mediana viva:

| | mediana del morfogeno |
|---|---|
| aristas **viables** (f > 0 al sembrarlas), 8 de 36 | 3.08e-4 |
| aristas **no viables**, 28 de 36 | 4.43e-3 |

> **Spearman(morfogeno, f) = −0.805, P = 3.3·10⁻⁹.**
>
> Las cuatro aristas de mayor morfogeno son todas no viables; las cuatro de
> mayor f son todas viables.

La correlacion es fuertemente **negativa**: alli donde el tejido mas pide un
vaso es justo donde un brote no puede mantenerse. El mecanismo es directo y no
hay que postularlo: una region esta hipoxica porque el flujo no llega, y sin
flujo no hay cizalla que sostenga un vaso nuevo. El coste marginal al sembrar
vale 3.02 mientras el morfogeno vale 3.0e-3; para que el morfogeno solo
sostuviera el brote haria falta **lambda ~ 1000**, frente al 2 operativo.

Eso da una lectura del brote futil, que es un hecho descrito de la vasculatura
tumoral: el tumor brota masivamente hacia las zonas hipoxicas y esos vasos
regresan. El modelo dice **por que**, sin ingrediente adicional: la senal y la
viabilidad hemodinamica estan anticorreladas en una red optima de resistencia.

### 24.3 Y la viabilidad no es una propiedad de cada arista

El control `by="viable"` elige por el propio campo de adaptacion, lo que ningun
vaso puede saber: sirve para separar "el modelo no puede brotar" de "la senal
apunta mal". **Tambien da recambio cero**, y la razon importa: el campo se
evalua sembrando las 36 candidatas a la vez, pero `sprout` abre solo las 4
mejores, y con 4 abiertas el campo es otro (f = −3.1e-2 en las mismas aristas
que puntuaban positivo).

Es decir, **que un brote sobreviva depende de que otros brotes se abran a la
vez**. La viabilidad no es una propiedad de la arista sino del conjunto que se
abre simultaneamente. Es la no convexidad del paper B dicha en terminos de
crecimiento: el conjunto factible no es convexo, de modo que no hay un criterio
local de apertura, y por eso ni un oraculo por arista consigue hacer prender un
brote.

### 24.4 Lo que queda abierto

Con muerte reversible, seleccion por morfogeno, por hipoxia, al azar o por
oraculo, y calibres de siembra entre 0.003 y 0.5 de la mediana, el recambio es
**cero en todos los casos**: D identica a cinco decimales, b1 constante,
fraccion hipoxica constante a lo largo de seis estadios. El estado es punto
fijo tambien del operador de crecimiento.

Quitar la muerte absorbente, que era mi candidato a "el cambio de mayor retorno
que queda", **no basta**. Las dos salidas que quedan, y ninguna es una
tuerca de este modelo:

1. **Apertura colectiva.** Abrir conjuntos coordinados de aristas (un camino
   completo hacia la region hipoxica, no aristas sueltas), que es lo que hace
   un brote real: crece guiado hasta anastomosar. Eso es busqueda sobre
   caminos, no perturbacion de una arista.
2. **Demanda creciente.** Anadir sumideros por estadios, de modo que aparezca
   caida de presion donde antes no la habia. La angiogenesis la dispara
   **demanda nueva**, no la reapertura de aristas en un campo de demanda fijo.

La segunda es la que corresponde al tumor y la que `cooption` ya empieza a
tocar por el lado del presupuesto; falta hacerlo por el lado de la geometria.

---

## 25. La angiogénesis prende: ventana de viabilidad en el consumo tumoral

> **Corrección (23 dic 2026).** Lo que sigue se conserva como registro, pero estas
> conclusiones ya no se sostienen:
>
> * **La ventana 1.5 a 5 no es general.** Se midió a un solo calibre de siembra
>   (0.2 × mediana), con la red congelada y tejido de grafo. Con tejido FEM y calibre
>   libre no se cierra a consumo alto. Lo general es el calibre crítico (§26).
> * **La apertura colectiva no "cierra tres órdenes de magnitud".** El ×1000 de las
>   aristas sueltas y el 8 % de las rutas se midieron a calibres de siembra distintos.
> * **La cizalla no es constante en todo el rango**: a consumo 1 vale 0.0139.
> * **"La misma ruta" en §25.6 no se comprobó**: la ruta se buscó de nuevo en otro estado.
> * **"Roba perfusión al resto" no está demostrado**: en el modelo el intercambio de
>   oxígeno baja con el calibre, y eso también sube la hipoxia.
> * **`--domain-seed` no cambia nada** cuando todos los nodos son sumideros. Las
>   réplicas independientes salen de `nucleation.make_net`.
> * `tumor` corre a un solo tamaño aunque se pase `--sizes`.

Las dos salidas de §24.4 se implementaron y se midieron. La primera (apertura
colectiva) no basta por sí sola. La segunda (demanda creciente) estaba mal
planteada por mí, y al corregirla aparece el primer brote que sobrevive en todo
el proyecto.

### 25.1 Apertura colectiva: se acerca tres órdenes de magnitud, y aun así falla

`NoriaModel.path_candidates` genera rutas anastomóticas sobre el subgrafo de
aristas muertas: por cada uno de los nodos más hipóxicos que tocan una arista
cerrada, Dijkstra sobre aristas muertas, y cada par de nodos alcanzados da una
ruta u ← t → v con ramas disjuntas. `sprout_path` siembra cada ruta completa a
calibre `seed_rel` por la mediana viva, evalúa el campo de adaptación en ella y
se queda con la de mayor min f sobre la ruta, porque la arista más débil decide
si la ruta entera muere. Es un **oráculo**, no biología: ningún vaso puede
evaluar f antes de crecer. Sirve para separar "el modelo no admite brotes
colectivos" de "la señal no sabe encontrarlos".

Sobre el punto fijo de referencia (nx = 12, b = 1.6, λ = 2, O_frac = 0.90,
tejido de grafo, 266 aristas vivas, 142 cerradas, kkt = 2.4e-6), con 400 rutas
evaluadas a dos calibres de siembra:

| seed_rel | n rutas | max min f | mediana | min | con f > 0 |
|---|---|---|---|---|---|
| 0.50 | 400 | −1.474e−3 | −7.744e−3 | −9.613e−3 | 0 |
| 0.10 | 400 | −1.797e−3 | −1.137e−2 | −1.373e−2 | 0 |

Ninguna ruta es viable. Pero la descomposición de la mejor ruta cambia el
diagnóstico de §24.2 por completo:

| seed_rel | cizalla η⟨Q²⟩/k² | λm | coste ημg′(k) | déficit |
|---|---|---|---|---|
| 0.50 | 0.011 | 0.002 | 0.0140 | 7.1 % |
| 0.10 | 0.016 | 0.002 | 0.0195 | 7.7 % |

Con aristas sueltas el coste marginal era 3.02 contra un morfógeno de 3.0e−3:
un factor de mil. Con anastomosis el déficit es del **8 %**. La apertura
colectiva cierra tres órdenes de magnitud. El mecanismo era el correcto; lo que
faltaba era el último 8 %.

### 25.2 Demanda de perfusión sola: cortocircuito hidráulico, no angiogénesis

`Net.set_sink_weights` sube la extracción de los sumideros dentro del disco
tumoral. A amplitud 2 la mejor ruta pasa a min f = +1.4e−2, y a toda amplitud
mayor sigue positiva. Parece que funciona, y no funciona: **la fracción
hipóxica cae a 0.000 en cuanto la amplitud pasa de 1**.

La razón es estructural. En este modelo la fuente de oxígeno es
s = β|Q| ℓ χ(k), proporcional al caudal. Subir la extracción sube el caudal y
con él la oxigenación. La hipoxia se apaga, el morfógeno se apaga, y lo que
queda es una ruta que conduce por razones puramente hidráulicas. Eso es un
cortocircuito, no un brote.

El error era mío y de bulto: confundí **demanda de perfusión** (el sumidero de
Kirchhoff) con **consumo de oxígeno** (el término de reacción del tejido). Un
tumor es las dos cosas, y hacen cosas opuestas sobre la señal angiogénica.

### 25.3 Consumo tumoral: el término que faltaba

`NoriaModel.set_consumption` hace el consumo un campo nodal y refactoriza el
operador de oxígeno. En "graph" es diag(k_cons) + D_O L; en "fem" se mantiene
la simetría con D(√k) M D(√k), que con k_cons constante devuelve exactamente
k_cons · M. El disco tumoral multiplica el consumo local.

Barrido del consumo a demanda de perfusión sin alterar (nx = 12, λ = 2,
siembra a 0.2 × mediana viva, 100 rutas candidatas por punto):

| consumo | hip_tum | μ | min f | cizalla | λm | coste | m_ruta/m_viva |
|---|---|---|---|---|---|---|---|
| 1.0 | 0.077 | 0.01295 | −8.243e−4 | 0.0139 | 0.0015 | 0.0169 | 2.714 |
| 1.5 | 0.808 | 0.01487 | **+2.977e−3** | 0.0169 | 0.0048 | 0.0194 | 1.956 |
| 2.0 | 1.000 | 0.01903 | **+3.162e−3** | 0.0169 | 0.0106 | 0.0249 | 1.632 |
| 2.5 | 1.000 | 0.02280 | **+2.496e−3** | 0.0169 | 0.0149 | 0.0298 | 1.484 |
| 3.0 | 1.000 | 0.02573 | **+1.860e−3** | 0.0169 | 0.0182 | 0.0337 | 1.417 |
| 4.0 | 1.000 | 0.02987 | **+8.881e−4** | 0.0169 | 0.0228 | 0.0391 | 1.357 |
| 5.0 | 1.000 | 0.03267 | **+1.692e−4** | 0.0169 | 0.0258 | 0.0427 | 1.326 |
| 6.0 | 1.000 | 0.03469 | −3.917e−4 | 0.0169 | 0.0280 | 0.0454 | 1.307 |
| 8.0 | 1.000 | 0.03745 | −1.222e−3 | 0.0169 | 0.0308 | 0.0490 | 1.283 |
| 12.0 | 1.000 | 0.04052 | −2.267e−3 | 0.0169 | 0.0338 | 0.0530 | 1.256 |
| 16.0 | 1.000 | 0.04222 | −2.911e−3 | 0.0169 | 0.0354 | 0.0552 | 1.240 |

**Hay una ventana.** El brote es viable entre consumo 1.5 y 5 (muestreado), y no
lo es ni por debajo ni por encima. La cizalla es constante en 0.0169 en todo el
rango: quien paga el brote es el morfógeno, no el flujo. Es el primer punto del
proyecto en que el brazo angiogénico, y no el hidráulico, sostiene un vaso.

### 25.4 Por qué se cierra la ventana por arriba

El morfógeno de la ruta crece con el consumo (0.0015 → 0.0354) pero el coste
crece más rápido (0.0169 → 0.0552), porque μ es el precio del presupuesto y
sube con el morfógeno **medio sobre las aristas vivas**. El presupuesto es duro:
λm entra en el empuje de toda arista y μ lo renormaliza. Una subida global del
morfógeno se cancela a sí misma.

La columna que lo dice es la última: el exceso local m_ruta/m_viva cae
monótonamente de 2.714 a 1.240, y el cruce f = 0 cae donde ese cociente vale
≈ 1.31. Lo que abre un vaso no es la señal absoluta sino **el exceso de señal
sobre la media de la red**. Y el consumo alto, al hipoxiar todo el dominio
(hip_tum e hipoxia global saturan), destruye el contraste que lo hacía posible.

Esto es una predicción con contenido: un núcleo tumoral intensamente hipóxico
debe vascularizar peor por unidad de VEGF que un borde moderadamente hipóxico,
a masa endotelial total fija. Es la geometría clínica conocida (núcleo
avascular, corona vascularizada) saliendo de la restricción de presupuesto, no
puesta a mano.

### 25.5 El umbral de calibre: f > 0 no es un punto, es una banda

A consumo 2, variando sólo el calibre de la ruta y reproyectando el resto al
presupuesto:

| k/mediana | min f |
|---|---|
| 0.0187 (suelo) | −7.8e−3 |
| 0.05 | −1.67e−3 |
| **0.10** | **+1.42e−3** |
| 0.20 | +3.18e−3 |
| 0.30 | +3.41e−3 |
| 0.50 | +2.76e−3 |
| 1.00 | +1.09e−3 |
| 1.49 | +1.27e−4 |

f es positiva entre ≈ 0.07 y ≈ 1.5 × la mediana. Hay un **punto fijo inferior
inestable** en 0.07: por debajo la ruta decae al suelo y la muerte absorbente la
mata. Sembrar fino no es gratis, y sembrar grueso tampoco: hay una banda.

### 25.6 El protocolo importa, y eso es un resultado

Dos corridas dinámicas, ambas con la misma ruta y la misma siembra
(seed_rel = 0.2), max_steps = 10000:

| protocolo | min f al sembrar | sobreviven | nacidas | muertas | recambio |
|---|---|---|---|---|---|
| tumor y brote a la vez, consumo 1 (control) | −8.2e−4 | 0/2 | 0 | 0 | 0.0000 |
| tumor y brote a la vez, consumo 2 | +3.2e−3 | 0/2 | 0 | 7 | 0.0270 |
| tumor primero, brote después, consumo 2 | +4.1e−5 | **2/2** | **2** | 0 | 0.0077 |

Sembrar al mismo tiempo que se enciende el tumor mata el brote aunque f sea
positiva en la siembra: el transitorio global lo empuja por debajo del umbral de
§25.5 y la muerte absorbente lo absorbe. Dejar que la red se adapte primero al
tumor (estadio A: 266 → 259 vivas, kkt = 1.7e−5, hipoxia 0.444, hip_tum 0.827) y
brotar después (estadio B) da el primer brote que prende.

Y no sólo sobrevive. Las dos aristas sembradas a 0.2 × mediana terminan en
**2.70 y 1.31 × la mediana**: pasan de capilar a estar entre los vasos mayores
de la red. Hipoxia 0.444 → 0.500, hip_tum 0.885.

Que la hipoxia **suba** tras brotar es consecuencia del presupuesto duro: los
dos vasos nuevos se pagan con calibre de todos los demás. El modelo predice
angiogénesis que roba perfusión al resto, que es la ineficiencia conocida de la
vasculatura tumoral.

### 25.7 Lo que esto es y lo que no es

Es: la demostración de que el mecanismo existe en este modelo, con el
diagnóstico cuantitativo de por qué no existía antes (señal insuficiente en
aristas sueltas; contraste destruido a consumo alto; umbral de calibre).

No es: un resultado. n = 1 semilla, n = 1 enrejado, un punto de operación, un
oráculo en la selección de ruta, tejido de grafo, y kkt entre 1.3e−5 y 1.7e−5,
por encima del umbral de confianza de 1e−5, porque el servicio de cómputo
limitó cada relajación a 10 000 pasos. Falta: réplicas de semilla, la ventana a
tejido FEM, la ventana contra el tamaño, y sustituir el oráculo por una regla
que un vaso pueda ejecutar (crecimiento guiado por gradiente de m hasta
anastomosar, que es lo que la biología hace y lo que §24.4 llamaba apertura
colectiva).

## 26. Cota de participación: qué vasos puede sostener la cizalla

T_e = C_e R_e, con R_e la resistencia entre los extremos de e en toda la red, y s_e la
parte del presupuesto en e. Para 0 < γ < 1, en todo estado estable y con cualquier carga:

* precio fijo: T_e ≥ (1−γ)/2
* presupuesto fijo: T_e ≥ (1−γ)/2 + (1+γ) s_e/2
* lazos: E − N + 1 ≤ (N − 2)(1+γ)/(1−γ), por el teorema de Foster

**Prueba.** En x = ln κ, la segunda variación es H(z) = 2 zᵀMz − (1−γ) Σ p_e z_e², con
p_e = potencia disipada, M_ee = p_e T_e y M·1 = p. Precio fijo: z = 1_e. Presupuesto
fijo: z = 1_e − s_e·1, que cumple Σ p z = 0. La carga sólo entra por p_e y se cancela.

**Señal local** S_e(κ_e), con η = −dlnS/dlnκ y φ = S/(G+S): 2T(1−φ) + ηφ ≥ 1−γ. Un vaso
bajo la cota necesita η > 1−γ, sin importar la intensidad de la señal.

**Comprobado** (`run_bound.py`, 12 redes por condición): 61 088 vasos, 0 violaciones; con
señal, 12 413 vasos bajo la cota y ninguno con η ≤ 1−γ. En redes medidas
(`run_real.py`), 380 de 3749 vasos en lazos tienen T < 1/4.

**Límites.** Es condición necesaria, no suficiente. Supone estado estacionario. Una
señal que se transporta o que comparten varios vasos no deriva de un potencial, y ahí la
cota con señal no está probada.

### 26.1 Relación con los artículos previos (24 dic 2026)

* **Notación.** Aquí γ es el exponente que en PRE y JNET se llama α = b/2. El manuscrito usa α y w.
* **La cota no depende de los coeficientes c_e** del costo: vale para c_e = ℓ^(3b/2), para el costo
  extensivo en longitud y para c_e = 1. Tampoco cambia si cada vaso tiene su propio blanco de cizalla.
* **Vale para cualquier regla que baje D + λC** (o D a presupuesto fijo). Incluye la movilidad
  acoplada de JNET, simétrica y definida positiva, y señales conducidas mientras la parte simétrica de su
  movilidad sea definida positiva.
* **Óptimos de PRE** (`run_pre_states.py`, release v2.0.0): 13 166 estados, 2 061 888 canales en redes con
  lazos, 0 violaciones, razón mínima T/cota = 1.16. Hay que usar el corte 1e-5 de ese código: por debajo
  quedan canales numéricamente muertos.
* **b = 0.74 en arterias:** cota T = 0.315 y 526 de 3749 vasos por debajo.
* **T no pronostica temprano** qué vaso sobrevive en un plexo denso (`run_fate.py`): AUC 0.61 a 0.66,
  contra 0.75 a 0.77 del flujo.
* **Al quitar una señal** (`run_removal.py`) se cierran 2073 de 2081 vasos bajo la cota.

### 26.2 Revisión de la demostración (24 dic 2026)

El núcleo es correcto (`check_proof.py`: derivadas segundas contra diferencias finitas, error menor a 1e-8). Se precisó:

* **Estable** significa que atrae a todos los estados cercanos. De ahí sale que es mínimo local.
* Un vaso bajo la cota hace **inestable a la red**; no siempre es él quien se cierra.
* Que cada vaso tenga su propio blanco de cizalla sólo reescala c_e **a precio fijo**. A presupuesto fijo
  no está probado.
* **Presiones prescritas:** la cota a precio fijo vale con los nodos de presión fija puestos a cero. Esa
  resistencia nunca es mayor, así que T < (1−α)/2 también la viola.
* **Señal con presupuesto fijo:** la condición exacta lleva una corrección de orden s_e (ver Methods).
* Un vaso con segmentos en serie cuenta como uno sólo si no hay carga en sus nodos interiores.

## 27. Tumor: señal metabólica, colapso y bloqueo (24 dic 2026)

Señal S_e = S0 ln(1 + D/Q_e). Si sólo cambia el vaso e, Q ∝ w^(1−T), así que

    η = (1−T) x / [(1+x) ln(1+x)],   x = D/Q.

* Vaso con buen desvío (T → 0): cumple η > 1−α si D/Q < 3.92 (α = 1/2) o 1.74 (α = 0.37).
* Vaso sin desvío (T = 1): η = 0. La señal puede dar como máximo (1+α)/2 de su impulso.
* La señal acopla los vasos y no deriva de un potencial: estas condiciones se comprueban, no se demuestran.

**Campaña** (`run_tumor.py`, 48 redes, 21 demandas, 1008 estados): 6867 vasos bajo el límite, todos con
η > 1−α; al bloquear se cierran 6851. Sobre el límite se cierran 1403 de 47 586.
**Colapso** (`run_collapse.py`, 24 redes): el vaso que acapara tiene T entre 0.35 y 1 y la condición de la señal casi
en igualdad (mediana de la diferencia absoluta 0.07 y 0.06).
**Umbral de cierre:** es fijo (1e-9 del mayor vaso inicial). Con uno relativo al vaso mayor, el que acapara
borraba a los demás y desconectaba la red.
**Datos públicos** (`run_blockade.py`): lazos por vaso en MC38 (DC101) y KPL-4 (bevacizumab).

### 27.1 Tumor completo (REANIMATE, 24 dic 2026)

`spatialGraph_RIN.am` (OSF ZH9EU): 18 093 nodos, 26 118 vasos, 7.7 x 5.9 x 10.5 mm, vóxel de 10.5 µm.
Radios punto por punto, así que se integra la resistencia a lo largo de cada vaso y no se fusionan segmentos.
892 vasos vuelven a su propio nodo y se descartan. Foster da 18 092 = N − 1, así que T está bien calculado.

**16.2% de 21 327 vasos en lazos bajo la cota** (T = 1/4). Controles: error de 10% en diámetros, 16.6 a 17.0%;
medio vóxel en cada radio, 20.3%; sólo vasos más anchos que 2.5 vóxeles, 2.0%; un vaso por grupo paralelo, 13.2%;
contrayendo los más cortos que dos diámetros, 16.5%; viscosidad constante, 14.4%.
**Al intercambiar conductancias: 13.2% (P = 0.05), o sea MÁS bajo la cota que al azar.** Es la dirección contraria
a la del FaDu. Se reporta así.

### 27.2 Precedente de Pries 1998 (24 dic 2026)

El apéndice A de Pries, Secomb y Gaehtgens 1998 ya tiene nuestra cota en su caso más simple.
Para un segmento alimentado por presión constante a través de una resistencia fija R0, con r = R0/R_e,
su condición de estabilidad con cizalla sola es **r > 1/3**. En nuestra notación el único camino externo
entre los extremos del vaso es R0, así que R_eff = R_e R0/(R_e+R0) y **T = r/(1+r)**. Entonces
r > 1/3 equivale a **T > 1/4**, que es exactamente (1−α)/2 con α = 1/2. La correspondencia no es casual:
su blanco de cizalla constante es el de un costo proporcional al volumen, o sea α = 1/2.
También piden k_m > 1/4 para estabilizar con señal metabólica a presión fija (ahí T = 0).

Verificado numéricamente con bound.solve. Hay que citarlo como precedente, no como novedad nuestra.
Lo nuestro es: cualquier vaso de cualquier red, cualquier carga, cualquier costo cóncavo, y T calculable
desde la anatomía.
