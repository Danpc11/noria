# Revisión de literatura y vías de generalización

Búsqueda hecha el 8 de octubre de 2026. Sólo se listan trabajos que cambian algo
concreto del modelo, no los que simplemente están cerca del tema.

---

## 1. El hallazgo que más debería cambiar el encuadre: Pries–Secomb

Hay una teoría de la adaptación vascular con **dos canales sensoriales**,
anterior en veinticinco años, que resuelve el mismo problema y que el borrador
no cita. Es el trabajo de Pries, Secomb y Gaehtgens sobre adaptación estructural.

Sus tres afirmaciones, y lo que cada una le hace al modelo:

**(i) La cizalla sola no basta.** En sus simulaciones, adaptar sólo a la cizalla
colapsa las estructuras de red complejas a canales únicos. Hacen falta respuestas
a estímulos hemodinámicos *y* metabólicos para obtener redes funcionalmente
adecuadas. Esto es exactamente la dicotomía de los dos brazos, formulada en 1998
y validada sobre una red mesentérica de rata con 576 segmentos medidos *in vivo*.

**(ii) El segundo canal propaga la señal AGUAS ARRIBA por la pared del vaso**
(«conducted responses», acopladas por uniones gap). No es un morfógeno isótropo
que difunde por el tejido: es un operador **direccional** sobre el grafo, que
sigue el flujo en sentido inverso.

**(iii) La hipótesis del cortocircuito.** Pries, Höpfner, le Noble, Dewhirst y
Secomb (*Nat Rev Cancer* 10:587, 2010) proponen que la comunicación vascular
deteriorada en redes tumorales, que lleva a cortocircuito funcional, es una causa
primaria de la microcirculación disfuncional y la hipoxia local en el cáncer.

### Qué le hace esto al trabajo C

Mucho, y a favor. El punto (ii) es una fuente de no reciprocidad **más fuerte y
mejor documentada** que la difusión del morfógeno: un operador de propagación
aguas arriba es manifiestamente no simétrico, no una composición de dos difusiones
que casi conmutan. El punto (iii) es la paradoja de perfusión del borrador dicha
en otro idioma, y con el mecanismo invertido: aquí el cortocircuito no emerge de
χ(κ) sino de la pérdida del canal de comunicación.

La reformulación que sugiero, y que ya está implementada:

> El tumor no es un fallo del relevo entre dos brazos. Es la **pérdida del canal
> ascendente**. El brazo de cizalla sobrevive, el canal conducido se degrada, y lo
> que queda es precisamente la dinámica que no deriva de ningún potencial.

Eso convierte ρ (la ganancia de la propagación aguas arriba) en el parámetro de
control fisiológico que el modelo no tenía, con lectura molecular inmediata —
conexinas de unión gap, Cx37/Cx40/Cx43 — y con un experimento obvio: bloquear
las uniones gap en un chip vascularizado y medir si Θ cruza.

**Implementado en `noria.py`** como `rho_cond`: S = (I − ρW)⁻¹d, con W la matriz
de reparto de caudal aguas arriba. W es subestocástica por filas y no simétrica.
Su derivada respecto de κ **sí** está incluida en el jacobiano analítico: con W
congelada el jacobiano se desvía un 2 % de las diferencias finitas, y con ella
derivada el error baja a 9.3·10⁻⁸.

Referencias: Pries, Secomb & Gaehtgens, *Structural adaptation and stability of
microvascular networks* (1998); Pries et al., *Nat Rev Cancer* 10:587 (2010);
Secomb, Dewhirst & Pries, *Basic Clin Pharmacol Toxicol* 110:63 (2012); Reglin,
Secomb & Pries, *Front Physiol* 8:813 (2017); Hacking, VanBavel & Spaan, *Shear
stress is not sufficient to control growth of vascular networks*.

---

## 2. Cooptación: el ingrediente que falta está en la literatura, con nombre

El fallo de d_max documentado en el README no es un misterio. La compresión del
vaso cooptado por las propias células tumorales es el mecanismo estándar: las
células que rodean el vaso lo comprimen y eso genera un núcleo tumoral hipóxico.

La maquinaria mecánica ya está cuantificada. Stylianopoulos y colaboradores
(*PNAS* 109:15101, 2012; 111, 2014) desarrollaron el modelo de tensión sólida
inducida por crecimiento y midieron su magnitud en tumores humanos y animales
frescos; la compresión de vasos por tensión sólida es, en su formulación, un sello
de todos los tumores sólidos, y aliviarla descomprime los vasos y mejora la
perfusión. Es una estrategia distinta de la normalización vascular de Jain.

Y hay un modelo basado en agentes muy reciente (*PLoS Comput Biol*, 2026) que
simula exactamente la oclusión y poda de vasos por compresión de células vecinas,
con un resultado no obvio: hace falta fricción célula–matriz para que se generen
gradientes de presión sólida suficientes para ocluir; con arrastre de Stokes
dominante los gradientes se disipan y la compresión es despreciable.

### Qué hacer

Activar la oclusión deja de ser «ajustar el modelo al resultado que quiero» y pasa
a ser incorporar un mecanismo medido. El código ya lo admite: `kmax` acepta un
vector por arista, así que un tope de calibre decreciente con el estadio sobre las
aristas libres de la región tumoral es la oclusión. Lo que el modelo predeciría
entonces, y es contrastable: d_max del vaso cooptado crece **porque** el lecho
peritumoral se cierra, no porque el huésped responda a nada — es decir, el
crecimiento de calibre y la caída de densidad de longitud deben ser el mismo
evento, que es justo lo que reporta el trabajo de glioma (fracción de volumen y
diámetro medio suben mientras la densidad de longitud baja en estadio avanzado).

Nota clínica relevante para §5.5 del borrador: la revisión de Jain de 2026 en
*Cell* sobre veinticinco años de normalización sitúa la cooptación como mecanismo
de resistencia a la terapia anti-VEGF. La ausencia de ventana de normalización en
el modelo y la resistencia anti-angiogénica de los tumores cooptantes son
consistentes; conviene decirlo.

Referencias: Stylianopoulos et al., *PNAS* 109:15101 (2012) y 111 (2014); revisión
de cooptación en *Front Oncol* / *Angiogenesis* (glioblastoma, 2019); modelo ABM
de compresión vascular, *PLoS Comput Biol* (2026); Jain et al., *Cell* (2026).

---

## 3. Coste de pared: el exponente universal no existe

Marchesi (arXiv:2603.13687, v2 marzo 2026, ya citado por el paper A) demuestra
algo que afecta directamente al resultado x = 2 + b.

Si al coste de Murray se le añade el tejido de la pared, con la ley empírica de
espesor h(r) = c₀r^p y p ≈ 0.77 en mamíferos, aparece un tercer término ∝ r^(1+p)
cuyos exponentes son inconmensurables con los otros dos. El coste deja de ser
homogéneo. Y por la ecuación funcional de Cauchy, la homogeneidad es **necesaria
y suficiente** para que exista un exponente de bifurcación universal: sin ella no
hay ninguno. La ley cúbica de Murray queda identificada como una degeneración
singular de la familia de costes, no como un principio general. El mecanismo fija
el exponente de bifurcación simétrica en [2.90, 2.94] a partir de parámetros
medidos independientemente, y además rompe la degeneración topológica de Murray,
acotando el número óptimo de ramas a enteros pequeños.

### Qué le hace al trabajo C

El `x = 2 + b` verificado a cinco decimales es correcto **y es una propiedad de la
homogeneidad del coste elegido**, no del sistema vascular. Con coste de pared,
x pasa a depender del caudal: x = x(Q). Eso tiene dos consecuencias opuestas:

* **Buena.** Explica el x ≈ 2.7 medido sin tener que postular b ≈ 0.7. La
  atribución del borrador («el x ≈ 2.7 medido corresponde a b ≈ 0.7») tiene ahora
  una alternativa competidora que hay que descartar explícitamente, porque un
  revisor que conozca este preprint la planteará.
* **Mala.** Marchesi acota el mecanismo de pared a [2.90, 2.94], que cierra sólo
  un tercio de la brecha empírica. Los dos efectos pueden coexistir, y
  distinguirlos requiere medir longitud, radio y caudal en los mismos vasos — que
  es exactamente lo que ya pide el Apéndice D del paper A.

**Implementado** como `c_wall` y `p_wall`: g(κ) = κ^γ + c_wall·κ^((1+p)/4), con
κ ∝ r⁴. Con c_wall = 0 se recupera exactamente el modelo anterior. La reproyección
al presupuesto deja de tener forma cerrada y se resuelve con Newton escalar en
log s. El jacobiano analítico generalizado valida contra diferencias finitas a
2.2·10⁻⁷.

Hay además una serie del mismo autor que conviene mirar antes de enviar:
arXiv:2603.14691 (principio variacional unificado con impedancia de onda),
arXiv:2604.10476 (origen dinámico de la ley de Kleiber), arXiv:2605.03219
(principio de inconmensurabilidad). El título del primero se solapa peligrosamente
con el del borrador de C; conviene al menos diferenciarse explícitamente.

---

## 4. La vía dinámica que el borrador no probó: pulsatilidad

El borrador ensayó cuatro caminos al régimen oscilatorio y los cuatro se alejaban.
Hay un quinto que no está en la lista, y es físico, no un factor s inventado.

*Hierarchical Loop Stabilization in Periodically Driven Elastic Networks*
(arXiv:2503.19681) propone una regla de adaptación que incorpora la pulsatilidad
de corto plazo en la señal de remodelado de largo plazo, en vasos elásticos, y
sigue siendo consistente con la minimización de disipación y coste metabólico. El
punto importante: cuando la dinámica pulsátil de corto plazo determina la señal de
remodelado, las estructuras de largo plazo son **fundamentalmente distintas** de
las que se obtienen con la regla cuasi-estacionaria, y la frontera de bucles se
mueve en el rango γ > 1/2.

Es, hasta donde veo, el único mando físico identificado que podría mover la
distancia a la Hopf — y el borrador lo tiene a un factor 2.5. El retardo
endotelial que sí se ensayó (sin Hopf hasta τ = 1600) es un retardo puro; la
pulsatilidad introduce además una escala temporal rápida acoplada al remodelado,
que es otra cosa.

Complementario: *Length-scale selection in adaptive transport networks*
(arXiv:2605.16130, mayo 2026) identifica un mecanismo intrínseco de selección de
escala en el límite continuo, con números críticos k_c ≈ 2.655 y R_c ≈ 36.39, y lo
describe como una ruta **dinámica** a la formación de red que complementa las
interpretaciones por minimización de energía. Es la versión continua del problema
y permitiría hacer el análisis de estabilidad lineal analíticamente en vez de
numéricamente — lo que acabaría de una vez con la discusión sobre autovalores
espurios.

---

## 5. El marco teórico que generaliza Θ

Θ = máx|Im μ| / máx|Re μ| es un criterio **local y lineal**: dice que no hay
potencial en un entorno del punto fijo. Hay dos marcos que lo generalizan y que
responderían a la objeción obvia de un revisor («¿y lejos del punto fijo?»).

**(a) Descomposición de Helmholtz y cuasipotencial.** Todo campo admite
f = −a∇V + l con ⟨l, ∇V⟩ = 0, donde V es el cuasipotencial de Freidlin–Wentzell,
solución estacionaria de la ecuación de Hamilton–Jacobi. El campo l es ortogonal
a ∇V en todo punto y hace circular las trayectorias alrededor de los conjuntos de
nivel. El cociente de magnitudes entre la parte rotacional y la de gradiente es
una medida **global** de no gradientez, y existe maquinaria numérica (métodos
ordenados tipo OLIM, SOS, identificación dispersa) para calcularla.

Esto es la generalización natural de Θ: Θ > 0 dice que no hay potencial
**localmente**; ‖l‖/‖a∇V‖ dice **cuánto** no lo hay, en toda la cuenca. Y resuelve
el problema que el borrador declara como incómodo —que Θ > 0 no tiene consecuencia
dinámica medible—, porque el cuasipotencial sí tiene consecuencia observable: fija
las tasas de transición entre estados y la forma de la distribución estacionaria
bajo ruido. Un sistema con l grande y Re μ negativo no oscila, pero **sí** tiene
una medida estacionaria no Gibbsiana, y eso es medible en un ensemble de redes.

**(b) GENERIC y el enfoque de teoría de fluctuaciones macroscópicas.** El marco
GENERIC acopla parte disipativa y parte conservativa de forma termodinámicamente
consistente. Hay una advertencia que importa: la estructura GENERIC sólo aparece
si el sistema microscópico subyacente combina dinámica estocástica en balance
detallado con una deriva determinista, de modo que la clase de sistemas con esa
estructura es bastante limitada. Las descomposiciones basadas en fuerzas, en
cambio, valen siempre que se identifique el cuasipotencial. Para C eso significa:
intentar meter el modelo en GENERIC probablemente falle, y la vía correcta es la
descomposición de fuerzas.

Referencias: Freidlin–Wentzell; Ao y colaboradores (arXiv:1204.6496);
arXiv:2103.14384 (estructuras variacionales más allá de los flujos gradiente);
arXiv:1809.09987 y arXiv:2409.06886 (cálculo del cuasipotencial).

---

## 6. No reciprocidad: el contexto se ha movido mucho desde 2021

El borrador cita Fruchart–Hanai–Littlewood–Vitelli (2021). Hay una revisión de
2026 de Fruchart y Vitelli, *Nonreciprocal many-body physics* (arXiv:2602.11111),
que es la referencia a citar ahora.

Dos trabajos concretos son más útiles que la revisión:

* **Brauns & Marchetti, *Nonreciprocal Pattern Formation of Conserved Fields*,
  PRX 14:021014 (2024).** El presupuesto duro de masa endotelial es una **ley de
  conservación**, y éste es el marco para campos acoplados no recíprocamente *con
  conservación*. Es literalmente el caso de C, y cambia qué bifurcaciones son
  posibles: con conservación, el modo de escalado uniforme es neutro y la
  bifurcación relevante es de longitud de onda finita, no de Hopf homogénea.
  Puede ser que la Hopf que el borrador buscó a factor 2.5 no sea la bifurcación
  correcta a buscar.
* **Un mecanismo topológico para oscilaciones globales robustas en redes
  biológicas**, *Nat Commun* 15:6453 (2024). Toca directamente la compuerta
  topológica desde el otro lado: qué estructura de red permite oscilación global
  robusta.

También relevante para la clase del problema: Berner & Yanchuk, *Adaptive
dynamical networks*, *Physics Reports* 1031:1 (2023) — la revisión de redes con
acoplamiento adaptativo, que es exactamente la categoría matemática de C.

---

## 7. Lo más cercano en el nicho exacto

* Martens & Klemm, *Bifurcations in adaptive vascular networks: toward model
  calibration*, *Chaos* 33 (2023). Es el trabajo más próximo al de C y hay que
  citarlo: bifurcaciones en redes vasculares adaptativas, con calibración.
* Martens & Klemm, *Transitions from trees to cycles in adaptive flow networks*,
  *Front Phys* 5 (2017) — ya está en el paper A como ref. [19].
* *Non-local transitions and ground state switching in the self-organization of
  vascular networks* (arXiv:2407.04120). Transiciones no locales y cambio de
  estado fundamental: es el fenómeno que explica por qué los dos solvers de C
  encuentran soportes distintos, y da el lenguaje para reportarlo.
* Haskovec, Markowich & Perthame, y la serie sobre el sistema elíptico–parabólico
  de formación de redes biológicas: el límite continuo de Hu–Cai, con un trabajo
  específico sobre **asimetría y número de condición** del sistema. Es el marco
  donde la pregunta de C —¿cuándo deja de haber funcional?— se puede plantear
  analíticamente.

---

## 8. Orden de prioridad que yo seguiría

1. **Reencuadrar C sobre Pries–Secomb.** Es gratis, está implementado, y convierte
   un resultado matemático sin consecuencia en una hipótesis fisiológica con
   parámetro de control (ρ), lectura molecular (conexinas) y experimento. Además
   protege contra la objeción de novedad: sin esto, C parece reinventar los dos
   brazos de 1998.
2. **Sustituir Θ por la descomposición de fuerzas.** Responde a la objeción de que
   Θ > 0 es dinámicamente mudo, porque el cuasipotencial sí tiene firma observable.
3. **Activar la oclusión** con su control pareado, citando la mecánica de tensión
   sólida. Deja de ser ajuste.
4. **Coste de pared** como control: comprobar si el x ≈ 2.7 medido se explica por
   b ≈ 0.7, por pared, o por los dos. Si no se distingue, decirlo.
5. **Pulsatilidad**, sólo si 1–4 no bastan. Es el único mando físico restante hacia
   la bifurcación, pero añadirlo con la intención de encontrar la Hopf es
   exactamente el riesgo contra el que advierte §9 del borrador.
