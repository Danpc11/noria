# Qué clase de modelo es esto

Búsqueda en matemáticas, física y teoría de control del objeto que hemos
encontrado. El resultado es que **no hace falta inventar nada**: el sistema cae
exactamente en tres marcos existentes y bien desarrollados, y los tres coinciden
en señalar lo mismo. Lo que el barrido numérico identificó como el único
ingrediente superviviente —que el conjunto hipóxico Λ sea propio— es, en el
lenguaje de esos marcos, una **frontera libre que cierra un lazo de
realimentación no colocado**.

---

## 1. El objeto, dicho en limpio

```
κ̇ = Π_M( −∇D(κ) )  +  λ · A·G_m·Λ(κ)·G_O·Aᵀ · s(κ)
      └── flujo gradiente        └── lazo cerrado a través del tejido
          proyectado                  con compuerta Λ
```

Tres piezas:

1. un **flujo gradiente proyectado** sobre la variedad de presupuesto;
2. un lazo de realimentación en el que el actuador es Aᵀ (el vaso entrega
   oxígeno a los nodos) y el sensor es A (el vaso lee el morfógeno en los
   nodos);
3. entre los dos, un **proyector Λ = diag(1_{h>0})** determinado por la propia
   solución: la frontera del conjunto hipóxico.

Cada pieza tiene su literatura.

---

## 2. Marco I — frontera libre / problema del obstáculo (matemáticas)

**Es el marco principal.** h = max(0, O\* − O) no es «una no linealidad»: es la
condición de complementariedad de un **problema del obstáculo**, y ∂Λ es una
**frontera libre**. En la literatura de tumores esto es exactamente el núcleo
necrótico, y hay escuela desde los noventa.

Lo que esa literatura ya tiene y nosotros no:

* **Existencia y estabilidad asintótica** de la solución radialmente simétrica
  (Friedman y Reitich 1999, 2001; Friedman y Hu 2006).
* **Bifurcaciones que rompen la simetría** desde esa solución, con un parámetro
  de agresividad tumoral μ y una sucesión de valores críticos μ₂ < μ₃ < … , cada
  uno asociado a un modo angular (Friedman y Reitich, *Trans. AMS* 353, 1587,
  2001; Borisovich y Friedman, *Indiana Univ. Math. J.* 54, 927, 2005; Fontelos
  y Friedman en 3D).
* **Y, lo decisivo: bifurcación de Hopf.** Friedman y Hu, *Stability and
  instability of Liapunov–Schmidt and Hopf bifurcation for a free boundary
  problem arising in a tumor model*, *Trans. AMS* 360, 5291 (2008).
* El tratamiento moderno plantea el núcleo necrótico **como un problema del
  obstáculo en la presión**, con la frontera interna determinada implícitamente
  en cada instante por la frontera libre de ese obstáculo, y hay trabajo de
  2026 sobre inestabilidad del borde inducida por realimentación de presión
  (arXiv:2608.30796) y solvers acoplados de integral de frontera y obstáculo
  (arXiv:2602.12790).

### Qué le hace al trabajo C

Es el golpe más fuerte de toda la búsqueda. El borrador declara, tras ensayar
cuatro caminos, que «la fase oscilatoria queda a un factor 2.5 y ningún camino
físico la alcanza». **La Hopf que no encontrabas existe y está demostrada en
esta clase de modelos — y la genera la frontera libre.** No la generan ni los
bucles ni el retardo ni la resonancia: la genera el interfaz.

Esto convierte el resultado numérico del turno anterior (Λ = I → Θ = 0;
Λ propio → Θ = 2·10⁻²) de hallazgo aislado en **caso particular de un teorema
conocido**. Y da la vía analítica: en vez de buscar la bifurcación barriendo
parámetros, se plantea Liapunov–Schmidt sobre la frontera libre, que es lo que
hace esa escuela.

Precio a pagar, y hay que decirlo: significa que la parte «el tumor no minimiza
ningún funcional» deja de ser una afirmación nueva sobre vasculatura y pasa a
ser una instancia de algo sabido sobre fronteras libres. La novedad hay que
reubicarla en **qué** frontera libre (hipóxica, no necrótica) y en que vive sobre
un **grafo de flujo con presupuesto**, no en un dominio continuo.

---

## 3. Marco II — realimentación no colocada (teoría de control, aeroelasticidad)

El resultado espectral que llevamos tres turnos midiendo es un clásico del
control de estructuras flexibles, y explica Λ con una sola frase.

En un sistema con operador A autoadjunto, control B y observación C, **cuando
C = B\* el sensor y el actuador se llaman colocados**, y entonces la
realimentación es *positiva real*: el lazo cerrado es disipativo y el espectro
se queda donde debe. **No colocado**, el lazo cerrado deja de ser disipativo, el
operador se vuelve no normal, aparecen ceros de fase no mínima y el sistema
puede volverse inestable a ganancia alta. Es el mecanismo del **flutter**
aeroelástico: dos subsistemas que se leen por operadores distintos intercambian
energía y una pareja de autovalores cruza al semiplano derecho.

Nuestro lazo:

| | operador |
|---|---|
| actuación (vaso → tejido) | Aᵀ, pesada por χ(κ): entrega a **todos** los nodos |
| sensado (tejido → vaso) | A, pero sólo a través de **Λ**: lee sólo donde hay hipoxia |

Con Λ = I, sensor y actuador son adjuntos uno del otro: **colocados**, lazo
positivo real, espectro real. Con Λ propio, el sensor ve un subconjunto estricto
de donde actúa el actuador: **no colocados**, lazo no disipativo, espectro
complejo. Eso es literalmente lo que miden nuestras tablas, y explica por qué la
asimetría de norma miente (0.18 de asimetría con espectro real) mientras el
espectro no: la colocación es una propiedad de operadores, no de normas.

### Qué le hace al trabajo C

Da el **enunciado limpio** que le falta al borrador, y en un lenguaje que un
referee de física entiende sin preámbulo:

> La vasculatura sana es un lazo **colocado**: entrega oxígeno donde lee la
> demanda. El tumor es un lazo **no colocado**: entrega en todas partes y lee
> sólo en los parches hipóxicos. La no reciprocidad es descolocación
> sensor–actuador, y la frontera del conjunto hipóxico es lo que la mide.

También reencuadra el canal conducido de Pries–Secomb: propagar la señal aguas
arriba es **deliberadamente** no colocado, y es lo que permite al tejido sano
corregir donde no puede medir. Que el tumor pierda ese canal no es sólo perder
información: es cambiar la geometría del lazo.

---

## 4. Marco III — sistemas dinámicos proyectados y proceso de barrido (análisis no suave)

Para el presupuesto duro y el suelo de poda existe formalismo propio. Un
**sistema dinámico proyectado** (Nagurney y Zhang 1995) es
ẋ = Π_K(x, −F(x)), con Π_K la derivada direccional de la proyección sobre un
convexo K; equivale a ẋ = prox_{T_xK}(−F(x)), proyección sobre el **cono
tangente**, y en el interior de K coincide con −F(x). Es la versión con fuerza
del **proceso de barrido de Moreau**, que se recupera cuando F = 0. Estos
sistemas son equivalentes a una clase de inclusiones diferenciales, y hay
caracterización completa de **pares de Liapunov no suaves** para procesos de
barrido perturbados y para sistemas de complementariedad con gradiente
(Hantoute y Vilches, *Optim. Lett.* 12, 1773, 2018; Jourani y Vilches, *JDE* 266,
5168, 2019).

### Qué le hace al trabajo C

Resuelve el hueco 2 de `FORMALISMO.md` §8 —«el sistema es suave a trozos y no
hay teoría aquí»—. Sí la hay. Nuestro `project()` es exactamente Π_K y la
muerte absorbente es la activación de una restricción κ_e ≥ κ_min. Y los pares
de Liapunov no suaves son la herramienta correcta para preguntar si D sigue
siendo Liapunov al atravesar las fronteras de celda, que es lo que no sabemos
demostrar.

---

## 5. Lo que los tres marcos dicen a la vez

Los tres apuntan al mismo sitio desde direcciones distintas:

| marco | qué identifica como la fuente | qué aporta |
|---|---|---|
| frontera libre / obstáculo | la interfaz ∂Λ | **teoremas de Hopf y de ruptura de simetría** |
| control no colocado | Λ rompe C = B\* | el enunciado físico y el criterio espectral |
| sistemas proyectados | la restricción activa | existencia, unicidad, Liapunov no suave |

Y los tres coinciden en que **b₁ no aparece por ninguna parte**. Ninguno de los
tres marcos hace depender la obstrucción de la topología de la red. Eso es
consistencia externa con la refutación numérica de §11 de `FORMALISMO.md`, y es
la razón más fuerte para abandonar la compuerta topológica como tesis central.

---

## 6. Qué cambia en el programa

**El enunciado central pasa a ser:**

> La adaptación vascular es un flujo gradiente proyectado cerrado por una
> realimentación tisular. El lazo es colocado mientras el tejido no tenga
> interfaz hipóxica, y pierde la estructura variacional en cuanto la tiene. La
> frontera libre del conjunto hipóxico es el objeto que separa lo sano de lo
> patológico.

**Lo que hay que hacer, en orden:**

1. **Límite continuo y Liapunov–Schmidt.** Pasar el modelo al continuo
   (Haskovec–Markowich–Perthame para la parte vascular, obstáculo para Λ) y
   aplicar el método de Friedman–Hu. Si la Hopf aparece analíticamente, se acabó
   el barrido de parámetros. Es el trabajo más caro y el de mayor retorno.
2. **Perímetro de ∂Λ como orden-parámetro.** Sustituir Θ, que está mal
   condicionado cerca de la marginalidad, por una cantidad geométrica de la
   frontera libre. Es medible en histología y no tiene denominador que se anule.
3. **Test de colocación.** Un diagnóstico espectral barato: medir cuánto se
   aparta C de B\*, es decir ‖A Λ − (Λ A)\*‖ en la métrica adecuada, y comprobar
   que predice Θ mejor que b₁ y que la fracción hipóxica. Si el marco II es
   correcto, debe hacerlo.
4. **Pares de Liapunov no suaves** para decidir si D sigue decreciendo al cruzar
   fronteras de celda. Cierra el hueco de rigor del formalismo.

**Lo que hay que citar y no está citado:** la escuela de Friedman sobre
fronteras libres en tumores (es la que ya demostró lo que buscábamos), la
literatura de colocación sensor–actuador, y Nagurney–Zhang / Moreau para la
parte no suave. Sin esas tres, el trabajo parece reinventar tres ruedas a la vez.

---

## 7. Una advertencia honesta sobre la novedad

Encontrar el marco correcto reduce la novedad aparente del trabajo, y conviene
asumirlo antes de que lo haga un referee. La afirmación «el tumor no minimiza
ningún funcional» es, dentro del marco I, esperable: los problemas de frontera
libre de este tipo **no** son flujos gradiente en general, y se sabe desde hace
veinte años que admiten Hopf.

Lo que sigue siendo nuestro:

* el objeto vive sobre un **grafo de flujo con presupuesto**, no en un dominio
  continuo, y eso cambia qué es la frontera libre (un subconjunto de nodos, no
  una curva) y permite la pregunta topológica que ningún trabajo continuo puede
  plantear — aunque la respuesta haya salido negativa;
* la **frontera hipóxica**, no la necrótica: ∂Λ está donde O = O\*, mucho antes
  de que haya muerte celular, y es la que gobierna el remodelado;
* el **criterio invariante** Θ y su contraste con Ω, que la literatura de
  frontera libre no usa porque allí se trabaja con modos angulares;
* la **conexión con Pries–Secomb**: el canal conducido como descolocación
  deliberada y fisiológica.

Eso sigue siendo un artículo. Pero es un artículo sobre fronteras libres en
redes de flujo, no sobre topología vascular.
