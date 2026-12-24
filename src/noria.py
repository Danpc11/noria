"""
noria.py — Nucleo del paquete NORIA (remodelado vascular no reciproco).

Cambios respecto de vasculo.py (los tres que importan):

  (1) JACOBIANO ANALITICO. El jacobiano por diferencias finitas de un campo
      con regla de congelacion no es fiable cerca del suelo de poda: es el
      origen documentado de los tres autovalores positivos espurios. Aqui el
      jacobiano se deriva en cerrado, incluida la cadena
          k -> Q -> O2 -> hipoxia -> morfogeno -> k
      y el multiplicador de presupuesto. El unico ingrediente no suave
      (max(0, O*-O) y el suelo de poda) entra como mascara explicita, de modo
      que se sabe exactamente donde el campo no es diferenciable.

  (2) PRESUPUESTO DURO SIN ZOMBIS. En v1, project() reescalaba TODAS las
      aristas, incluidas las congeladas en kmin; con s>1 eso las levantaba por
      encima del suelo, las descongelaba y les permitia regresar. Esa es la
      hipotesis principal del desacuerdo 127 vs 254 aristas vivas entre los dos
      solvers. Aqui la muerte es absorbente (mascara `dead` persistente) y la
      reproyeccion solo toca aristas vivas y no anfitrionas.

  (3) COOPTACION. Un subconjunto H de aristas representa vasos del huesped
      preexistentes. No se pagan con el presupuesto endotelial del tumor
      (no entran en V), tienen suelo propio (no pueden adelgazar por debajo de
      su calibre anfitrion) y siguen una regla de cizalla con precio propio
      nu_h calibrado al estadio temprano. Al crecer el caudal que atraviesan,
      se dilatan: es el mecanismo que falta para reproducir d_max 27 -> 186 um
      y para que la hipoxia persista (chi(k) -> 0 en vaso grande => transporta
      y no entrega).

Convenio: k_e conductividad intrinseca (prop. a r^4), C_e = k_e/l_e,
          coste metabolico l_e k_e^gamma, gamma = b/2, x_bifurc = 2 + b.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg import eig, qr


# ----------------------------------------------------------------- geometria
def triangular_lattice(nx=12, ny=12, periodic_y=False):
    """Enrejado triangular. Con periodic_y las filas se cierran sobre si mismas.

    Por que periodico en la transversal: el morfogeno generado en el borde del
    dominio alcanza una fraccion apreciable del interior (con lm_rel = 0.3,
    un tercio del dominio), de modo que en enrejados abiertos la "interfaz"
    que gobierna la dinamica es la frontera EXTERNA y no una interfaz tisular
    (FORMALISMO 16.5). Cerrando la direccion transversal quedan solo dos
    bordes -entrada arterial y salida- que es lo que un corte de tejido
    perfundido tiene de verdad.

    Requiere ny par para que la paridad del desplazamiento de fila case al
    cerrar el cilindro.
    """
    if periodic_y and ny % 2:
        raise ValueError("periodic_y requiere ny par (paridad de las filas)")
    pos, idx = [], {}
    for j in range(ny):
        for i in range(nx):
            idx[(i, j)] = len(pos)
            pos.append((i + 0.5 * (j % 2), j * np.sqrt(3) / 2))
    pos = np.array(pos)
    edges = set()
    for (i, j), a in idx.items():
        cand = [(i + 1, j)]
        cand += [(i - 1, j + 1), (i, j + 1)] if j % 2 == 0 else [(i, j + 1), (i + 1, j + 1)]
        for (ci, cj) in cand:
            if periodic_y:
                cj = cj % ny
            c = (ci, cj)
            if c in idx and idx[c] != a:
                edges.add((min(a, idx[c]), max(a, idx[c])))
    return pos, np.array(sorted(edges))


class Net:
    """Geometria + operadores constantes + ensemble de demanda fluctuante."""

    def __init__(self, nx=12, ny=12, n_real=None, seed=0, stationary=False,
                 periodic_y=False):
        self.periodic_y = bool(periodic_y)
        self.Ly = ny * np.sqrt(3) / 2.0
        self.pos, self.edges = triangular_lattice(nx, ny, periodic_y)
        self.N, self.E = len(self.pos), len(self.edges)
        self.nx, self.ny = nx, ny
        d = self.pos[self.edges[:, 0]] - self.pos[self.edges[:, 1]]
        if self.periodic_y:            # convencion de imagen minima en y
            d[:, 1] -= self.Ly * np.round(d[:, 1] / self.Ly)
        self.l = np.linalg.norm(d, axis=1)
        self.mid = 0.5 * (self.pos[self.edges[:, 0]] + self.pos[self.edges[:, 1]])

        rows = np.repeat(np.arange(self.E), 2)
        cols = self.edges.ravel()
        vals = np.tile([1.0, -1.0], self.E)
        self.B = sp.csr_matrix((vals, (rows, cols)), shape=(self.E, self.N))
        self.Llat = (self.B.T @ self.B).tocsc()
        self.A_en = sp.csr_matrix(
            (np.full(2 * self.E, 0.5), (rows, cols)), shape=(self.E, self.N))
        self.A_ne = self.A_en.T.tocsr()

        xs, ys = self.pos[:, 0], self.pos[:, 1]
        self.inlet = int(np.argmin(xs + 1e-3 * np.abs(ys - ys.mean())))
        self.ground = self.inlet
        self.keep = np.setdiff1d(np.arange(self.N), [self.ground])
        self.Bd = np.asarray(self.B.todense())
        self.Bk = self.Bd[:, self.keep]

        if stationary:
            self.q = np.full(self.N, -1.0 / (self.N - 1)); self.q[self.inlet] = 1.0
            # DEMANDA ESTACIONARIA DISTRIBUIDA: una sola realizacion con la
            # fuente arterial y TODOS los sumideros a la vez. Es la carga
            # clasica de Hu-Cai / Ronellenfitsch, que a gamma > 1 sostiene
            # bucles: permite comparar carga estacionaria y fluctuante a igual
            # topologia, cosa imposible con una sola pareja fuente-sumidero,
            # donde el optimo es siempre un arbol.
            self.Qmat = self.q[self.keep][:, None].copy()
            self.M = 1
            self.stationary = True
            return
        self.stationary = False
        # ensemble de Corson-Katifori: fuente fija, un sumidero distinto cada vez
        sinks = np.setdiff1d(np.arange(self.N), [self.inlet])
        if n_real is not None and n_real < len(sinks):
            sinks = np.sort(np.random.default_rng(seed).choice(
                sinks, size=n_real, replace=False))
        self.sinks = sinks
        self.w_sink = np.ones(len(sinks))
        Qm = np.zeros((self.N, len(sinks)))
        Qm[self.inlet, :] = 1.0
        Qm[sinks, np.arange(len(sinks))] = -1.0
        self.Qmat = Qm[self.keep, :]
        self.M = len(sinks)

    def set_sink_weights(self, w):
        """Pesos de extraccion por sumidero: la realizacion j pasa a mover w_j.

        Es el unico mando con el que entra DEMANDA NUEVA. En el ensemble de
        Corson-Katifori cada nodo es sumidero en su propia realizacion, de modo
        que subir w_j sube el caudal que cruza la red hacia el nodo j y, con el,
        la caida de presion en su vecindad. Es la version de red de "el tumor
        crece y el tejido nuevo pide perfusion": la angiogenesis la dispara
        demanda nueva, no la reapertura de aristas en un campo de demanda fijo
        (FORMALISMO 24.4).

        El presupuesto V0 NO se toca: lo que cambia es la carga, no el material.
        """
        if getattr(self, "stationary", False):
            raise ValueError("pesos por sumidero solo en el ensemble fluctuante")
        w = np.asarray(w, float)
        if w.shape != (self.M,):
            raise ValueError("w debe tener un peso por sumidero")
        if np.any(w < 0):
            raise ValueError("los pesos de extraccion no pueden ser negativos")
        self.w_sink = w
        Qm = np.zeros((self.N, self.M))
        Qm[self.inlet, :] = w
        Qm[self.sinks, np.arange(self.M)] = -w
        self.Qmat = Qm[self.keep, :]
        return self.Qmat

    # --------------------------------------------------------- geometria
    def boundary(self):
        """Mascara de nodos de borde (grado menor que el del interior)."""
        deg = np.bincount(self.edges.ravel(), minlength=self.N)
        return deg < deg.max()

    def boundary_fraction(self):
        return float(self.boundary().mean())

    def interior(self):
        return ~self.boundary()

    def diffusion(self, ld_rel, lm_rel, kcons=1.0):
        """D_O y D_m a partir de longitudes de difusion RELATIVAS AL DOMINIO.

        Los operadores tisulares usan el laplaciano NO pesado del enrejado, de
        modo que sqrt(D/k) es una longitud en PASOS DE RED. Con D fijo, al
        crecer el enrejado la escala de difusion se encoge respecto al dominio y
        cualquier barrido de tamano queda confundido. Aqui se especifica la
        longitud como fraccion del lado del dominio y se devuelve el D que la
        realiza a cada tamano:

            l_pasos = ld_rel * L,  L = lado del dominio en pasos
            D_O = kcons * l_pasos^2,   D_m = l_pasos^2   (el de m tiene k = 1)
        """
        L = float(max(self.nx - 1, 1))
        return kcons * (ld_rel * L) ** 2, (lm_rel * L) ** 2

    # --------------------------------------------------------- cooptacion
    def host_path(self, frac_y=0.5):
        """Camino de aristas que cruza el dominio: el vaso del huesped cooptado.

        Devuelve una mascara booleana sobre aristas. Se construye como el
        camino mas corto (en longitud euclidea) desde la entrada arterial hasta
        el nodo mas lejano en x a la altura `frac_y` del dominio.
        """
        import heapq
        target = int(np.argmin(
            -self.pos[:, 0] + 5.0 * np.abs(self.pos[:, 1] - frac_y * self.pos[:, 1].max())))
        adj = [[] for _ in range(self.N)]
        for e, (u, v) in enumerate(self.edges):
            adj[u].append((v, self.l[e], e))
            adj[v].append((u, self.l[e], e))
        dist = np.full(self.N, np.inf)
        prev = np.full(self.N, -1, dtype=int)
        dist[self.inlet] = 0.0
        pq = [(0.0, self.inlet)]
        while pq:
            dcur, u = heapq.heappop(pq)
            if dcur > dist[u] + 1e-12:
                continue
            for v, w, e in adj[u]:
                if dcur + w < dist[v] - 1e-12:
                    dist[v] = dcur + w
                    prev[v] = e
                    heapq.heappush(pq, (dist[v], v))
        mask = np.zeros(self.E, dtype=bool)
        node = target
        while node != self.inlet and prev[node] >= 0:
            e = prev[node]
            mask[e] = True
            u, v = self.edges[e]
            node = v if node == u else u
        return mask


# ------------------------------------------------------------------ modelo
def chi(k, kc):
    return 1.0 / (1.0 + (k / kc) ** 2)


def dchi(k, kc):
    r = (k / kc) ** 2
    return -2.0 * k / kc ** 2 / (1.0 + r) ** 2


class NoriaModel:
    """dk/dt = [cizalla + lam*morfogeno] - multiplicador de presupuesto.

    Aristas libres: presupuesto duro V = sum_{libres} l k^gamma = V0.
    Aristas anfitrionas (cooptadas): regla de cizalla con precio propio nu_h,
    fuera del presupuesto, con suelo k >= host_floor.
    """

    def __init__(self, net: Net, V0, gamma=0.5, lam=0.0, eta=1.0, kc=0.5,
                 D_O=1.0, kcons=1.0, D_m=4.0, Otarget=0.6, beta=1.0,
                 kmin=1e-4, kmax=1e3, host_mask=None, host_floor=None, nu_h=0.0,
                 drive=1.0, c_wall=0.0, p_wall=0.77, rho_cond=0.0, w_cond=0.0,
                 tissue="graph"):
        self.net, self.gamma, self.lam, self.eta = net, float(gamma), float(lam), float(eta)
        self.kc, self.D_O, self.kcons, self.D_m = kc, D_O, kcons, D_m
        self.Otarget, self.beta = Otarget, beta
        self.kmin, self.V0, self.drive = kmin, float(V0), drive
        # kmax puede ser escalar o un vector por arista: un tope por arista es
        # como se modela la oclusion del lecho peritumoral (compresion mecanica
        # por la masa tumoral), que es un ingrediente OPCIONAL y se declara como
        # tal, no un ajuste encubierto.
        self.kmax = np.asarray(kmax, float) * np.ones(net.E) if np.ndim(kmax) == 0 else np.asarray(kmax, float)
        # --- operadores tisulares. "graph" usa el laplaciano NO pesado del
        # grafo de la red: la longitud de difusion queda en pasos de red y con
        # una constante geometrica no fijada (FORMALISMO 15.1). "fem" usa P1
        # sobre los triangulos del enrejado, con masa consistente, de modo que
        # sqrt(D/k) es una longitud fisica del dominio.
        self.tissue = str(tissue)
        if self.tissue == "fem":
            from fem_tissue import assemble
            K, Mm, self._tris, self._area = assemble(net)
            self._K_fem, self._M_fem = K, Mm
            self.lu_m = spla.splu((Mm + D_m * K).tocsc())
            self._Mh = Mm                 # h es un CAMPO: entra pesado por M
        elif self.tissue == "graph":
            self.lu_m = spla.splu((sp.eye(net.N) + D_m * net.Llat).tocsc())
            self._Mh = None
        else:
            raise ValueError("tissue debe ser 'graph' o 'fem'")
        self.kcons_vec = float(kcons) * np.ones(net.N)
        self._build_O()
        self.host = np.zeros(net.E, dtype=bool) if host_mask is None else np.asarray(host_mask, bool)
        self.free = ~self.host
        self.host_floor = host_floor
        self.nu_h = float(nu_h)
        # --- coste de pared (Marchesi, arXiv:2603.13687). El coste deja de ser
        # homogeneo: g(k) = k^gamma + c_wall * k^gamma_w con gamma_w = (1+p)/4
        # (pared ~ r^(1+p), k ~ r^4). Por el teorema de Cauchy la homogeneidad
        # es necesaria y suficiente para que exista un exponente de bifurcacion
        # UNIVERSAL: con c_wall > 0, x deja de ser 2+b y pasa a depender del
        # caudal. c_wall = 0 recupera exactamente el modelo anterior.
        self.c_wall = float(c_wall)
        self.gamma_w = (1.0 + float(p_wall)) / 4.0
        # --- respuesta conducida (Pries & Secomb). El morfogeno tisular es un
        # canal isotropo; el canal fisiologico conocido propaga la senal
        # metabolica AGUAS ARRIBA por la pared del vaso. Ese operador es
        # intrinsecamente direccional, luego no simetrizable: es una fuente de
        # no reciprocidad mas fuerte y mejor documentada que la difusion.
        # rho_cond in [0,1) es el ALCANCE de la propagacion aguas arriba
        # (radio espectral de W <= 1 por ser subestocastica por filas, luego
        # I - rho W es invertible si rho < 1); w_cond es su GANANCIA. Separarlos
        # es necesario: con un solo parametro el limite rho -> 0 no devuelve el
        # modelo sin canal conducido, sino el modelo con una copia local de la
        # hipoxia sumada al morfogeno.
        if not (0.0 <= float(rho_cond) < 1.0):
            raise ValueError("rho_cond debe estar en [0, 1)")
        self.rho_cond = float(rho_cond)
        self.w_cond = float(w_cond)
        self._Wup = None
        self.dead = np.zeros(net.E, dtype=bool)   # muerte absorbente
        self._GO = None
        self._Gm = None

    # -------------------------------------------- consumo tisular de oxigeno
    def _build_O(self):
        """Factoriza el operador de oxigeno con el consumo nodal vigente."""
        n = self.net
        kcv = self.kcons_vec
        if self.tissue == "fem":
            # coeficiente variable manteniendo la simetria; con kcv constante
            # devuelve exactamente kcons * M
            r = np.sqrt(kcv)
            Mk = sp.diags(r) @ self._M_fem @ sp.diags(r)
            self.lu_O = spla.splu((Mk + self.D_O * self._K_fem).tocsc())
        else:
            self.lu_O = spla.splu((sp.diags(kcv) + self.D_O * n.Llat).tocsc())
        self._GO = None
        self._Gm = None

    def set_consumption(self, kc_field):
        """Consumo de oxigeno por nodo. El tumor NO es solo demanda de
        perfusion: es tejido que consume mas oxigeno del que recibe.

        Subir solo el peso de extraccion del sumidero (`Net.set_sink_weights`)
        sube el caudal y, como en este modelo la fuente de oxigeno es
        s = beta |Q| l chi(k), sube tambien la oxigenacion: la hipoxia CAE y
        con ella la senal angiogenica. Ese es un cortocircuito hidraulico, no
        angiogenesis. El tumor se modela subiendo las dos cosas a la vez: el
        consumo (que sube la hipoxia y el morfogeno) y la demanda de perfusion
        (que sube la cizalla).
        """
        self.kcons_vec = np.asarray(kc_field, float) * np.ones(self.net.N)
        if np.any(self.kcons_vec <= 0):
            raise ValueError("el consumo debe ser positivo")
        self.kcons = float(self.kcons_vec.mean())
        self._build_O()
        return self.kcons_vec

    # ------------------------------------------------------------ densos
    def _dense_green(self):
        """Operadores de Green tisulares en forma densa (para el jacobiano)."""
        if self._GO is None:
            n = self.net.N
            I = np.eye(n)
            self._GO = np.column_stack([self.lu_O.solve(I[:, j]) for j in range(n)])
            self._Gm = np.column_stack([self.lu_m.solve(I[:, j]) for j in range(n)])
        return self._GO, self._Gm

    # ------------------------------------------------- coste generalizado
    def g_cost(self, k):
        v = k ** self.gamma
        if self.c_wall:
            v = v + self.c_wall * k ** self.gamma_w
        return v

    def dg_cost(self, k):
        v = self.gamma * k ** (self.gamma - 1.0)
        if self.c_wall:
            v = v + self.c_wall * self.gamma_w * k ** (self.gamma_w - 1.0)
        return v

    def d2g_cost(self, k):
        v = self.gamma * (self.gamma - 1.0) * k ** (self.gamma - 2.0)
        if self.c_wall:
            v = v + (self.c_wall * self.gamma_w * (self.gamma_w - 1.0)
                     * k ** (self.gamma_w - 2.0))
        return v

    # --------------------------------------- respuesta conducida aguas arriba
    def upstream_matrix(self, Qmean):
        """W[f, e] = fraccion del caudal de salida de la arista f que entra en
        la arista e. La senal metabolica se propaga AGUAS ARRIBA:
            S = d + rho * W S  =>  S = (I - rho W)^{-1} d.
        W es subestocastica por filas y manifiestamente no simetrica."""
        n = self.net
        W = np.zeros((n.E, n.E))
        head = np.where(Qmean >= 0, n.edges[:, 1], n.edges[:, 0])
        tail = np.where(Qmean >= 0, n.edges[:, 0], n.edges[:, 1])
        q = np.abs(Qmean)
        for nd in range(n.N):
            inc = np.where(head == nd)[0]          # aristas que entran al nodo
            out = np.where(tail == nd)[0]          # aristas que salen del nodo
            if len(inc) == 0 or len(out) == 0:
                continue
            tot = q[out].sum()
            if tot <= 0:
                continue
            W[np.ix_(inc, out)] = q[out][None, :] / tot
        return W

    def floor(self, k=None):
        f = np.full(self.net.E, self.kmin)
        if self.host_floor is not None:
            f[self.host] = self.host_floor
        return f

    # --------------------------------------------------------- estado
    def state(self, k, full=True, cross=False):
        n = self.net
        k = np.clip(k, self.floor(), self.kmax)
        C = k / n.l
        Lr = n.Bk.T @ (C[:, None] * n.Bk)
        lu = np.linalg.inv(Lr)                      # E ~ N, invertir es barato y reutilizable
        P = lu @ n.Qmat
        Qall = C[:, None] * (n.Bk @ P) * self.drive
        q2 = (Qall ** 2).mean(axis=1)
        qabs = np.abs(Qall).mean(axis=1)
        out = dict(k=k, C=C, Q=np.sqrt(q2), q2=q2, qabs=qabs, Qall=Qall, Lrinv=lu)
        if full or self.lam != 0.0:
            s = self.beta * qabs * n.l * chi(k, self.kc)
            O = self.lu_O.solve(n.A_ne @ s)
            h = np.maximum(0.0, self.Otarget - O)
            m = n.A_en @ self.lu_m.solve(h if self._Mh is None else self._Mh @ h)
            if self.w_cond:
                Qm = Qall.mean(axis=1)
                self._Wup = self.upstream_matrix(Qm)
                d = n.A_en @ h
                A = np.eye(n.E) - self.rho_cond * self._Wup
                m = m + self.w_cond * np.linalg.solve(A, d)
            out.update(s=s, O=O, h=h, m=m, hyp=float((h > 0).mean()), mbar=float(m.mean()))
        if cross:
            M = n.M
            out["S2"] = (Qall @ Qall.T) / M
            out["Ssg"] = (np.sign(Qall) @ Qall.T) / M
            out["T"] = C[:, None] * (n.Bk @ (lu @ n.Bk.T))
        return out

    # --------------------------------------------------------- campo
    def _mu(self, k, dr):
        g, l = self.gamma, self.net.l
        fr = self.free & self.live(k)   # una arista en el suelo NO fija el
                                        # multiplicador: w = l k^(g-1) diverge
                                        # y una sola arista moribunda secuestra
                                        # el presupuesto de toda la red.
        w = l * self.dg_cost(k)
        num = float(np.sum(w[fr] * dr[fr]))
        den = self.eta * float(np.sum(l[fr] * self.dg_cost(k[fr]) ** 2))
        return num / max(den, 1e-300), num, den

    def raw_field(self, k, st=None):
        """Campo antes de la mascara de congelacion (suave donde h>0 es fijo)."""
        if st is None:
            st = self.state(k, full=(self.lam != 0.0))
        g = self.gamma
        dr = self.eta * st["q2"] / k ** 2
        if self.lam != 0.0:
            dr = dr + self.lam * st["m"]
        mu, _, _ = self._mu(k, dr)
        f = dr - self.eta * mu * self.dg_cost(k)
        # anfitrionas: precio propio, fuera del presupuesto
        if self.host.any():
            f[self.host] = (dr[self.host]
                            - self.eta * self.nu_h * self.dg_cost(k[self.host]))
        return f, dr, mu, st

    def F(self, k):
        k = np.clip(k, self.floor(), self.kmax)
        f, _, _, _ = self.raw_field(k)
        fl = self.floor()
        frozen = ((k <= fl * (1 + 1e-9)) & (f < 0)) | self.dead
        f = np.where(frozen, 0.0, f)
        f = np.where((k >= self.kmax * (1 - 1e-12)) & (f > 0), 0.0, f)
        return f

    # --------------------------------------------- jacobiano analitico
    def jacobian(self, k, mask_frozen=True):
        """dF/dk exacto en el estado k (con el patron de hipoxia h>0 congelado).

        Devuelve J (E x E). Las filas/columnas de aristas muertas o congeladas
        se anulan si mask_frozen.
        """
        n, g, eta, lam = self.net, self.gamma, self.eta, self.lam
        st = self.state(k, full=True, cross=True)
        k = st["k"]
        q2, qabs, T, S2, Ssg = st["q2"], st["qabs"], st["T"], st["S2"], st["Ssg"]

        # d<Q^2>/dk  y  d<|Q|>/dk
        dq2 = -2.0 * S2 * T / k[None, :]
        dq2[np.diag_indices(n.E)] += 2.0 * q2 / k
        dqa = -1.0 * Ssg * T / k[None, :]
        dqa[np.diag_indices(n.E)] += qabs / k

        dr_dk = eta * (dq2 / k[:, None] ** 2)
        dr_dk[np.diag_indices(n.E)] += -2.0 * eta * q2 / k ** 3

        if lam != 0.0:
            GO, Gm = self._dense_green()
            X = chi(k, self.kc)
            ds = self.beta * n.l[:, None] * (X[:, None] * dqa)
            ds[np.diag_indices(n.E)] += self.beta * n.l * qabs * dchi(k, self.kc)
            dO = GO @ (n.A_ne @ ds)                    # N x E
            act = (st["h"] > 0).astype(float)
            dh = -act[:, None] * dO
            dm = n.A_en @ (Gm @ (dh if self._Mh is None else self._Mh @ dh))
            if self.w_cond:
                # Senal conducida S = (I - rho W)^{-1} d. W depende de k por el
                # reparto de caudal en cada nodo, de modo que su derivada NO es
                # despreciable: con W congelada el jacobiano se desvia un 2 %
                # de las diferencias finitas. Aqui se deriva tambien W.
                Gc = np.linalg.inv(np.eye(n.E) - self.rho_cond * self._Wup)
                Qm = st["Qall"].mean(axis=1)
                dQm = -(Qm[None, :] / k[None, :]).repeat(n.E, 0) * 0.0
                dQm = -(Qm / k)[None, :] * T
                dQm[np.diag_indices(n.E)] += Qm / k
                dq = np.sign(Qm)[:, None] * dQm              # d|Qm|/dk
                S = self.w_cond * (Gc @ (n.A_en @ st["h"]))
                q = np.abs(Qm)
                head = np.where(Qm >= 0, n.edges[:, 1], n.edges[:, 0])
                tail = np.where(Qm >= 0, n.edges[:, 0], n.edges[:, 1])
                R = np.zeros((n.E, n.E))
                for nd in range(n.N):
                    inc = np.where(head == nd)[0]
                    out = np.where(tail == nd)[0]
                    if len(inc) == 0 or len(out) == 0:
                        continue
                    Tt = q[out].sum()
                    if Tt <= 0:
                        continue
                    a = S[out] @ dq[out, :]
                    c = dq[out, :].sum(axis=0)
                    b = float(q[out] @ S[out])
                    R[inc, :] = (a - (b / Tt) * c) / Tt
                dm = dm + Gc @ (self.w_cond * (n.A_en @ dh) + self.rho_cond * R)
            dr_dk = dr_dk + lam * dm

        # multiplicador
        fr = self.free & self.live(k)
        dg, d2g = self.dg_cost(k), self.d2g_cost(k)
        w = n.l * dg
        dr = eta * q2 / k ** 2 + (lam * st["m"] if lam != 0.0 else 0.0)
        mu, num, den = self._mu(k, dr)
        dnum = (w * fr) @ dr_dk + (n.l * d2g * dr) * fr
        dden = np.zeros(n.E)
        dden[fr] = eta * n.l[fr] * 2.0 * dg[fr] * d2g[fr]
        dmu = dnum / max(den, 1e-300) - mu * dden / max(den, 1e-300)

        J = dr_dk.copy()
        J[np.ix_(self.free, np.arange(n.E))] -= eta * np.outer(dg[self.free], dmu)
        idx = np.where(self.free)[0]
        J[idx, idx] -= eta * mu * d2g[idx]
        if self.host.any():
            hidx = np.where(self.host)[0]
            J[hidx, hidx] -= eta * self.nu_h * d2g[hidx]

        if mask_frozen:
            fl = self.floor()
            f = self.F(k)
            frozen = self.dead | ((k <= fl * (1 + 1e-9)) & (f <= 0))
            J[frozen, :] = 0.0
            J[:, frozen] = 0.0
        return J, st

    def jacobian_fd(self, k, eps=1e-6):
        J = np.zeros((self.net.E, self.net.E))
        f0 = self.F(k)
        for i in range(self.net.E):
            dk = np.zeros_like(k)
            dk[i] = eps * max(k[i], 1e-3)
            J[:, i] = (self.F(k + dk) - f0) / dk[i]
        return J

    # ------------------------------- criterio de positividad real (pasividad)
    def passivity(self, k, tangent=True):
        """Margen de estabilidad GARANTIZADA por positividad real.

        Escribe el jacobiano como  J = J_s - lam*K,  con J_s el brazo de cizalla
        (gradiente proyectado) y K = M_tis * S' el lazo tisular. Tomando
        P = diag(l/eta), que es la inversa de la metrica del flujo gradiente:

            S := sym(P J_s) < 0        (el lazo abierto es estable)
            Q := sym(P K)

        Si Q >= 0 el lazo es PASIVO y V = x^T P x es funcion de Liapunov para
        TODO lam > 0: no hay Hopf a ninguna ganancia. Si Q tiene parte negativa,
        la garantia se pierde en

            lam* = 1 / mu_max,   mu_max = mayor autovalor generalizado de
                                 (Q, -S),

        que es una COTA INFERIOR rigurosa de la ganancia critica: por debajo de
        lam* el punto fijo es estable con certificado, no por inspeccion del
        espectro.

        A diferencia de Theta, lam* no tiene denominador que se anule cerca de
        la bifurcacion, y tiene unidades de ganancia: es la "distancia al
        regimen oscilatorio" medida sobre el mando fisico, no sobre un factor
        inventado.
        """
        from scipy.linalg import eigh
        lam = self.lam
        J_full, _ = self.jacobian(k)
        shear = NoriaModel.__new__(NoriaModel)
        shear.__dict__ = dict(self.__dict__)
        shear.lam = 0.0
        J_s, _ = shear.jacobian(k)
        K = (J_s - J_full) / lam if lam != 0.0 else None
        if K is None:
            return dict(lam_star=np.inf, passive=True, lmin_Q=0.0, lam=0.0)

        liv = self.live(k)
        idx = np.where(liv)[0]
        P = np.diag(self.net.l[idx] / self.eta)
        A_s, A_k = J_s[np.ix_(idx, idx)], K[np.ix_(idx, idx)]
        if tangent:
            gv = np.zeros(len(idx))
            sf = self.free[idx]
            gv[sf] = self.net.l[idx][sf] * self.dg_cost(k[idx][sf])
            nrm = np.linalg.norm(gv)
            if nrm > 0:
                Z = qr((gv / nrm)[:, None], mode="full")[0][:, 1:]
                A_s, A_k, P = Z.T @ A_s @ Z, Z.T @ A_k @ Z, Z.T @ P @ Z
        S = 0.5 * (P @ A_s + A_s.T @ P)
        Q = 0.5 * (P @ A_k + A_k.T @ P)
        # El lazo abierto tiene modos casi neutros: a nx = 16 y 20 aparece UN
        # autovalor positivo de orden 1e-6, del tamano del residuo de
        # convergencia, que invalidaba el criterio entero. Se deflacta ese
        # subespacio en vez de abandonar: se trabaja sobre los modos
        # genuinamente disipativos.
        wS, VS = eigh(S)
        scale = float(np.max(np.abs(wS)))
        tol = 1e-6 * scale   # minima deflacion: solo modos NO disipativos
        keep = wS < -tol
        n_neutral = int((~keep).sum())
        if keep.sum() < 2:
            return dict(lam_star=np.nan, passive=False, lmin_Q=np.nan,
                        lam=lam, open_loop_stable=False, n_neutral=n_neutral)
        if n_neutral:
            Vk = VS[:, keep]
            S = np.diag(wS[keep])
            Q = Vk.T @ Q @ Vk
        wQ = eigh(Q, eigvals_only=True)
        if wQ.min() >= -1e-12 * max(abs(wQ).max(), 1e-300):
            return dict(lam_star=np.inf, passive=True, lmin_Q=float(wQ.min()),
                        lam=lam, open_loop_stable=True, n_neutral=n_neutral)
        mu = eigh(Q, -S, eigvals_only=True)
        mu_max = float(mu.max())
        return dict(lam_star=float(1.0 / mu_max) if mu_max > 0 else np.inf,
                    passive=False, lmin_Q=float(wQ.min()), lam=lam,
                    open_loop_stable=True, n_neutral=n_neutral,
                    margin=float(1.0 / mu_max / lam)
                    if mu_max > 0 and lam > 0 else np.inf)

    # ------------------------------------------------- orden-parametro
    def live(self, k, tol=1e-6):
        fl = self.floor()
        return (~self.dead) & (k > fl * (1 + tol))

    def hypoxic(self, k, interior_only=False):
        """Conjunto hipoxico y su geometria, con O* tomado como esta: un
        parametro FISICO. La fraccion hipoxica es aqui una SALIDA del modelo.

        `interior_only` excluye los nodos de borde del dominio: en enrejados
        pequenos el borde es la mayoria de los nodos y contamina cualquier
        medida de interfaz interna.
        """
        st = self.state(k, full=True)
        hb = (st["h"] > 0)
        if interior_only:
            keep = self.net.interior()
            frac = float(hb[keep].mean()) if keep.any() else np.nan
            e_ok = keep[self.net.edges[:, 0]] & keep[self.net.edges[:, 1]]
        else:
            frac = float(hb.mean())
            e_ok = np.ones(self.net.E, bool)
        cut = hb[self.net.edges[:, 0]] != hb[self.net.edges[:, 1]]
        per = int(np.sum(cut & e_ok))
        # perimetro adimensional: aristas de corte sobre aristas disponibles
        denom = max(int(e_ok.sum()), 1)
        return dict(frac=frac, perimeter=per, perim_rel=per / denom,
                    O_min=float(st["O"].min()), O_max=float(st["O"].max()),
                    Otarget=float(self.Otarget))

    def hypoxia_margin(self, k):
        """Distancia relativa del estado a la frontera del conjunto hipoxico.

        h = max(0, O* - O) no es diferenciable donde O = O*. El jacobiano usa la
        mascara h > 0 congelada, lo que es legitimo SOLO si ningun nodo esta en
        la frontera. Devuelve min_i |O_i - O*| / O*: si es ~0, el jacobiano es
        una derivada lateral y Theta no es fiable en ese estado."""
        st = self.state(k, full=True)
        if "O" not in st:
            return np.inf
        return float(np.min(np.abs(st["O"] - self.Otarget)) /
                     max(abs(self.Otarget), 1e-300))

    def kkt(self, k):
        liv = self.live(k)
        if not liv.any():
            return 0.0
        return float(np.max(np.abs(self.F(k)[liv]) / k[liv]))

    def theta(self, k, tangent=True):
        """Theta = max|Im mu| / max|Re mu| sobre la subred viva, en el espacio
        tangente al presupuesto (se elimina la direccion de escalado uniforme
        que la reproyeccion anula)."""
        J, st = self.jacobian(k)
        liv = self.live(k)
        if liv.sum() < 2:
            return dict(theta=0.0, ncomplex=0, re_max=0.0, nlive=int(liv.sum()), eigs=np.array([]))
        Jl = J[np.ix_(liv, liv)]
        if tangent and (self.free & liv).any():
            gvec = np.zeros(liv.sum())
            sub_free = self.free[liv]
            kk = k[liv]
            gvec[sub_free] = self.net.l[liv][sub_free] * self.dg_cost(kk[sub_free])
            nrm = np.linalg.norm(gvec)
            if nrm > 0:
                gvec = gvec / nrm
                Z = qr(gvec[:, None], mode="full")[0][:, 1:]
                Jl = Z.T @ Jl @ Z
        ev = eig(Jl, right=False)
        re, im = ev.real, ev.imag
        den = max(np.max(np.abs(re)), 1e-300)
        res = self.kkt(k)
        marg = self.hypoxia_margin(k) if self.lam != 0.0 else np.inf
        # La restriccion al tangente solo es legitima en el punto fijo: la
        # identidad grad(V)^T J = -l g''(k) f tiene un segundo termino que se
        # anula unicamente cuando f = 0. Por eso Theta viene con su residuo.
        return dict(theta=float(np.max(np.abs(im)) / den),
                    ncomplex=int(np.sum(np.abs(im) > 1e-12 * den)),
                    re_max=float(np.max(re)), nlive=int(liv.sum()), eigs=ev,
                    kkt=res, hyp_margin=marg,
                    trustworthy=bool(res < 1e-5 and marg > 1e-6))

    # ------------------------------------------------------ topologia
    def b1(self, k):
        liv = self.live(k)
        import collections
        par = list(range(self.net.N))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        nodes = set()
        m = 0
        for e in np.where(liv)[0]:
            u, v = self.net.edges[e]
            nodes.add(int(u)); nodes.add(int(v)); m += 1
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
        comp = len({find(u) for u in nodes}) if nodes else 0
        return int(m - len(nodes) + comp)

    # --------------------------------------------------- reproyeccion
    def project(self, k):
        """Reproyeccion exacta al presupuesto. SOLO sobre aristas libres y
        vivas: las muertas quedan muertas (muerte absorbente), las anfitrionas
        no se pagan con el presupuesto del tumor."""
        fl = self.floor()
        k = np.clip(k, fl, self.kmax)
        k[self.dead] = self.kmin
        self.dead |= self.free & (k <= self.kmin * (1 + 1e-9))   # muerte absorbente
        k[self.dead] = self.kmin
        act = self.free & ~self.dead
        if not act.any():
            return k
        l, ka = self.net.l[act], k[act]
        if not self.c_wall:
            V = float(np.sum(l * ka ** self.gamma))
            s = (self.V0 / max(V, 1e-300)) ** (1.0 / self.gamma)
        else:
            # coste inhomogeneo: no hay reescalado en forma cerrada; Newton en
            # log s sobre  V(s) = sum l * g(s k) = V0, que es monotona creciente
            ls = 0.0
            for _ in range(80):
                ss = np.exp(ls)
                V = float(np.sum(l * self.g_cost(ss * ka)))
                dV = float(np.sum(l * self.dg_cost(ss * ka) * ss * ka))
                if abs(V - self.V0) <= 1e-13 * self.V0 or dV <= 0:
                    break
                ls -= (V - self.V0) / max(dV, 1e-300)
            s = float(np.exp(ls))
        k[act] = np.clip(ka * s, self.kmin, self.kmax[act])
        return k

    def kill(self, k, rel=1e-3):
        """Poda: una arista libre cuyo radio cae por debajo de `rel` veces el
        mayor radio se declara muerta.

        La muerte es absorbente DENTRO de una relajacion, lo que es necesario
        para que el soporte se estabilice y la trayectoria sea concatenacion
        finita de trozos suaves. Entre estadios, `sprout` puede revivirla: eso
        es la angiogenesis, y es lo unico que la hace posible.
        """
        r = k ** 0.25
        thr = rel * r.max()
        new = self.free & ~self.dead & (r < thr)
        self.dead |= new
        k = k.copy()
        k[self.dead] = self.kmin
        return k, int(new.sum())

    # ------------------------------------------------------- angiogenesis
    def sprout(self, k, frac=0.10, seed_rel=0.05, by="morphogen", rng=None):
        """Brote angiogenico: revive aristas muertas donde el tejido lo pide.

        Hasta aqui la muerte era absorbente para siempre, de modo que la red
        solo podia adelgazar: la ANGIOGENESIS estaba estructuralmente excluida
        del modelo, no por la fisica sino por esa regla. Medido sobre un punto
        fijo con 127 aristas cerradas, el campo de adaptacion evaluado en ellas
        a conductancia epsilon tiene f > 0 en el 55 % a eps = 1e-9: la fisica
        si admite brotes, era la regla la que los prohibia.

        Que arista brota. El morfogeno m_e esta definido en TODA arista, viva o
        no, porque es el campo tisular leido en su posicion. Brotan las aristas
        muertas con mayor m_e, que es la regla biologica (el brote va hacia el
        gradiente de VEGF) y no introduce ningun mando nuevo: usa el campo que
        el modelo ya calcula.

        Con que calibre. seed_rel por la mediana de las vivas, es decir un
        capilar fino. El brote NO se impone: se abre con calibre pequeno y la
        dinamica decide si sobrevive. Un brote que no transporta vuelve a morir
        en la relajacion siguiente, y eso es el recambio.

        El presupuesto no se relaja: la reproyeccion reparte V0 entre las
        vivas mas las nuevas, de modo que brotar CUESTA calibre a las demas.
        """
        cand = np.where(self.dead & self.free)[0]
        if len(cand) == 0:
            return k, 0
        n_new = max(1, int(round(frac * len(cand))))
        if by == "morphogen" and self.lam != 0.0:
            score = self.state(k, full=True)["m"][cand]
        elif by == "viable":
            # CONTROL, no biologia: elige por el propio campo de adaptacion
            # evaluado al calibre de siembra. Un vaso no puede saber esto; sirve
            # para separar "el modelo no puede brotar" de "la senal angiogenica
            # apunta donde el brote no sobrevive" (seccion 24.2).
            liv0 = self.live(k)
            med0 = float(np.median(k[liv0])) if liv0.any() else self.kmin
            ktry = k.copy()
            ktry[cand] = max(seed_rel * med0, self.kmin * (1.0 + 1e-6))
            keep = self.dead.copy()
            self.dead[cand] = False
            score = self.raw_field(ktry)[0][cand]
            self.dead = keep
        elif by == "random":
            rng = rng or np.random.default_rng(0)
            score = rng.standard_normal(len(cand))
        else:   # "hypoxia": el morfogeno sin pesar por lam
            score = self.net.A_en @ self.state(k, full=True)["h"]
            score = score[cand]
        pick = cand[np.argsort(score)[-n_new:]]
        liv = self.live(k)
        med = float(np.median(k[liv])) if liv.any() else self.kmin
        kseed = seed_rel * med
        # El suelo de poda kmin fija un calibre MINIMO de brote viable, y eso
        # acopla dos parametros que trataba como independientes: una arista
        # sembrada en kmin o por debajo la mata project() en el acto, pero la
        # supervivencia exige sembrar FINO (seccion 24.1). Si kmin > el calibre
        # pedido, no hay ventana y el brote es imposible a ese kmin: se declara
        # en vez de recortar en silencio, que es lo que hacia fracasar todas las
        # corridas con kmin_rel = 0.02.
        self.sprout_clamped = bool(kseed <= self.kmin)
        kseed = max(kseed, self.kmin * (1.0 + 1e-6))
        self.sprout_kseed, self.sprout_kseed_rel = kseed, kseed / med
        self.dead[pick] = False
        k = k.copy()
        k[pick] = kseed
        return self.project(k), int(len(pick))

    def _dijkstra(self, cost, sources, forbidden=None):
        """Camino mas corto multi-fuente sobre el enrejado con coste por arista.

        Devuelve (dist, prev_edge). `forbidden` es una mascara de aristas que no
        se pueden recorrer.
        """
        import heapq
        n = self.net
        adj = [[] for _ in range(n.N)]
        for e, (u, v) in enumerate(n.edges):
            if forbidden is not None and forbidden[e]:
                continue
            adj[u].append((v, cost[e], e))
            adj[v].append((u, cost[e], e))
        dist = np.full(n.N, np.inf)
        prev = np.full(n.N, -1, dtype=int)
        pq = []
        for s in np.atleast_1d(sources):
            dist[int(s)] = 0.0
            heapq.heappush(pq, (0.0, int(s)))
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist[u] + 1e-12:
                continue
            for v, w, e in adj[u]:
                if d + w < dist[v] - 1e-12:
                    dist[v] = d + w
                    prev[v] = e
                    heapq.heappush(pq, (dist[v], v))
        return dist, prev

    def _trace(self, prev, target, sources):
        """Aristas del camino que `prev` guarda desde `target` hacia atras."""
        n = self.net
        src = set(int(s) for s in np.atleast_1d(sources))
        out, node, guard = [], int(target), 0
        while node not in src and prev[node] >= 0 and guard < 10 * n.E:
            e = int(prev[node])
            out.append(e)
            u, v = n.edges[e]
            node = int(v) if node == int(u) else int(u)
            guard += 1
        return np.array(out, dtype=int)

    def potentials(self, st):
        """Potenciales nodales por realizacion, con el nodo de tierra a cero."""
        n = self.net
        pot = np.zeros((n.N, n.M))
        pot[n.keep, :] = st["Lrinv"] @ n.Qmat
        return pot

    def path_candidates(self, k, st=None, n_try=12, n_keep=30):
        """Rutas anastomoticas candidatas sobre el subgrafo de aristas MUERTAS.

        Una arista cerrada suelta no conduce porque sus dos extremos estan casi
        al mismo potencial: ese es el resultado medido en FORMALISMO 24.2-24.3,
        y por eso la viabilidad no es propiedad de la arista sino del conjunto
        que se abre a la vez. Una ANASTOMOSIS si conduce: es una ruta de
        aristas muertas que une dos nodos u, v con potenciales distintos
        pasando por el tejido hipoxico, de modo que el caudal que la atraviesa
        es (p_u - p_v) / R con R la resistencia de la ruta entera.

        Se generan asi: por cada uno de los `n_try` nodos mas hipoxicos que
        tocan alguna arista muerta, Dijkstra sobre el subgrafo muerto; cada par
        (u, v) alcanzado desde ese nodo da la ruta u <- t -> v. Se ordenan por
        el caudal cuadratico medio que predice la propia red,
        <(p_u - p_v)^2> / R^2, y se devuelven las `n_keep` mejores. La seleccion
        final NO usa esta heuristica: se evalua el campo de adaptacion en cada
        ruta (ver `sprout_path`).
        """
        n = self.net
        openable = self.dead & self.free
        if st is None:
            st = self.state(k, full=True)
        pot = self.potentials(st)
        h = st["h"]
        touch = np.zeros(n.N, dtype=bool)
        touch[n.edges[openable].ravel()] = True
        order = np.argsort(h)[::-1]
        seeds = [int(t) for t in order if touch[t] and h[t] > 0][:n_try]
        if not seeds:
            # sin tejido hipoxico tocando aristas cerradas no hay brote
            # angiogenico, pero la pregunta de si la FISICA admite una
            # anastomosis sigue en pie: se siembra por el orden de h igual.
            seeds = [int(t) for t in order if touch[t]][:n_try]
        cost = np.where(openable, n.l, np.inf)
        out = []
        for t in seeds:
            dist, prev = self._dijkstra(cost, [t], forbidden=~openable)
            reach = np.where(np.isfinite(dist) & (dist > 0))[0]
            if len(reach) < 2:
                continue
            paths = {int(u): self._trace(prev, int(u), [t]) for u in reach}
            for i, u in enumerate(reach):
                for v in reach[i + 1:]:
                    eu, ev = paths[int(u)], paths[int(v)]
                    route = np.union1d(eu, ev)
                    if len(route) == 0 or len(route) != len(eu) + len(ev):
                        continue          # ramas no disjuntas: no es anastomosis
                    R = float(np.sum(n.l[route]))
                    dp2 = float(np.mean((pot[u] - pot[v]) ** 2))
                    out.append((dp2 / R ** 2, route, int(u), int(v), int(t)))
        out.sort(key=lambda r: -r[0])
        return out[:n_keep]

    def sprout_path(self, k, seed_rel=0.05, n_try=12, n_keep=30, target=None):
        """Brote colectivo: abre una ANASTOMOSIS entera, no aristas sueltas.

        Un brote real no es una arista: crece guiado hasta anastomosar con otro
        vaso, y solo entonces conduce. Aqui se generan rutas candidatas con
        `path_candidates` y se elige la que el propio campo de adaptacion
        premia mas: se siembra la ruta completa a calibre `seed_rel` por la
        mediana viva, se evalua f en ella y se puntua por min f sobre la ruta,
        porque la arista mas debil es la que decide si la ruta entera muere.

        Esto es un ORACULO, no biologia: ningun vaso puede evaluar f antes de
        crecer. Sirve para separar dos cosas distintas: que el modelo no admita
        brotes colectivos, y que la senal angiogenica no sepa encontrarlos. Si
        ni siquiera la mejor ruta posible sobrevive, el limite es de la fisica.

        El presupuesto no se relaja: la ruta se paga con calibre de las demas.
        """
        n = self.net
        liv = self.live(k)
        if not (self.dead & self.free).any() or not liv.any():
            return k, 0
        st = self.state(k, full=True)
        med = float(np.median(k[liv]))
        kseed = seed_rel * med
        self.sprout_clamped = bool(kseed <= self.kmin)
        kseed = max(kseed, self.kmin * (1.0 + 1e-6))
        self.sprout_kseed, self.sprout_kseed_rel = kseed, kseed / med

        if target is not None:
            cands = [(np.nan, np.asarray(target, int), -1, -1, -1)]
        else:
            cands = self.path_candidates(k, st=st, n_try=n_try, n_keep=n_keep)
        if not cands:
            self.path_score, self.path_len, self.path_target = np.nan, 0, -1
            return k, 0
        keep = self.dead.copy()
        best = None
        for score, route, u, v, t in cands:
            ktry = k.copy()
            ktry[route] = kseed
            self.dead[route] = False
            fmin = float(self.raw_field(ktry)[0][route].min())
            self.dead = keep.copy()
            if best is None or fmin > best[0]:
                best = (fmin, route, u, v, t, score)
        self.path_score, self.path_fmin = float(best[5]), float(best[0])
        pick = np.asarray(best[1], dtype=int)
        self.path_target, self.path_len = int(best[4]), int(len(pick))
        self.path_ends = (int(best[2]), int(best[3]))
        if len(pick) == 0:
            return k, 0
        self.dead[pick] = False
        k = k.copy()
        k[pick] = kseed
        return self.project(k), int(len(pick))

    def tumor_nodes(self, radius, center=None):
        """Mascara de NODOS dentro del disco tumoral de radio `radius`."""
        n = self.net
        if center is None:
            center = np.array([n.pos[:, 0].mean(), n.pos[:, 1].mean()])
        d = n.pos - np.asarray(center, float)
        if n.periodic_y:
            d[:, 1] -= n.Ly * np.round(d[:, 1] / n.Ly)
        return np.linalg.norm(d, axis=1) <= float(radius)

    def tumor_sinks(self, radius, center=None):
        """Mascara de SUMIDEROS dentro del disco tumoral de radio `radius`."""
        return self.tumor_nodes(radius, center)[self.net.sinks]

    def grow_demand(self, k0, stages=8, r0=0.0, r1=0.35, amp=8.0, cons_amp=8.0,
                    center=None, sprout=None, seed_rel=0.05, frac=0.10,
                    max_steps=60000, prune_rel=1e-3,
                    tols=(2e-2, 5e-3, 1e-3, 2e-4), seed=0):
        """Tumor creciente: el disco se expande, consume mas y pide mas perfusion.

        En cada estadio el radio del disco pasa de `r0` a `r1` (fraccion del
        lado del dominio). Dentro del disco el consumo de oxigeno se multiplica
        por `cons_amp` y la extraccion de los sumideros por `amp`. Despues se
        relaja. Opcionalmente se brota entre estadios (`sprout` = "path",
        "morphogen", "hypoxia", "random").

        Las dos amplitudes hacen falta y hacen cosas opuestas. Subir solo la
        extraccion sube el caudal y, como la fuente de oxigeno es proporcional
        al caudal, APAGA la hipoxia: el resultado es un cortocircuito
        hidraulico sin senal angiogenica. Subir solo el consumo enciende la
        senal pero no la caida de presion. El tumor es las dos a la vez.

        Es la segunda salida de FORMALISMO 24.4: la caida de presion aparece
        donde antes no la habia, de modo que una arista cerrada en esa region
        deja de ser inviable por construccion.
        """
        rng = np.random.default_rng(seed)
        n = self.net
        L = float(max(n.nx - 1, 1))
        kc0 = self.kcons_vec.copy()
        k = self.solve_to_rest(k0.copy(), max_steps=max_steps,
                               prune_rel=prune_rel, tols=tols)["k"]
        prev = self.live(k).copy()
        rows = []
        for s in range(stages):
            frac_s = (s + 1) / float(stages)
            r = (r0 + (r1 - r0) * frac_s) * L
            tumn = self.tumor_nodes(r, center)
            tum = tumn[n.sinks]
            w = np.ones(n.M)
            w[tum] = amp
            n.set_sink_weights(w)
            kcv = kc0.copy()
            kcv[tumn] = kc0[tumn] * cons_amp
            self.set_consumption(kcv)
            n_sprout = 0
            if sprout == "path":
                k, n_sprout = self.sprout_path(k, seed_rel=seed_rel)
            elif sprout:
                k, n_sprout = self.sprout(k, frac=frac, seed_rel=seed_rel,
                                          by=sprout, rng=rng)
            out = self.solve_to_rest(k, max_steps=max_steps,
                                     prune_rel=prune_rel, tols=tols)
            k = out["k"]
            liv = self.live(k)
            born = int((liv & ~prev).sum())
            died = int((~liv & prev).sum())
            st = self.state(k, full=True)
            rows.append(dict(stage=s, r_tum=float(r / L), n_tum=int(tumn.sum()),
                             amp=float(amp), cons_amp=float(cons_amp),
                             hyp_tum=float((st["h"][tumn] > 0).mean()) if tumn.any() else 0.0,
                             n_sprout=n_sprout,
                             born=born, died=died,
                             turnover=(born + died) / max(int(liv.sum()), 1),
                             nlive=int(liv.sum()), b1=self.b1(k),
                             kkt=self.kkt(k),
                             D=float(np.sum(n.l * st["q2"] / k)),
                             hyp=float((st["h"] > 0).mean()),
                             hier=float((k[liv] ** 0.25).max() /
                                        (k[liv] ** 0.25).mean())))
            prev = liv.copy()
        return dict(k=k, stages=rows)

    def grow(self, k0, stages=8, frac=0.10, seed_rel=0.05, by="morphogen",
             max_steps=60000, prune_rel=1e-3, tols=(2e-2, 5e-3, 1e-3, 2e-4),
             seed=0):
        """Remodelado por estadios: relajar, brotar, relajar.

        Es el protocolo de crecimiento por etapas del paper A, que reabre las
        conexiones podadas en cada etapa, llevado al caso con brazo morfogenico.

        Devuelve una fila por estadio con el RECAMBIO, que es la cantidad que
        este modelo nunca habia podido producir: la fraccion de aristas que
        cambian de estado entre estadios consecutivos. Si el recambio decae a
        cero, la red converge y no hay remodelado perpetuo; si se estabiliza en
        un valor positivo con estadisticas agregadas estacionarias, eso ES el
        recambio sostenido que motiva todo el trabajo.
        """
        rng = np.random.default_rng(seed)
        k = self.solve_to_rest(k0.copy(), max_steps=max_steps,
                               prune_rel=prune_rel, tols=tols)["k"]
        prev = self.live(k).copy()
        rows = []
        for s in range(stages):
            if by == "path":
                k, n_sprout = self.sprout_path(k, seed_rel=seed_rel)
            else:
                k, n_sprout = self.sprout(k, frac=frac, seed_rel=seed_rel,
                                          by=by, rng=rng)
            out = self.solve_to_rest(k, max_steps=max_steps,
                                     prune_rel=prune_rel, tols=tols)
            k = out["k"]
            liv = self.live(k)
            born = int((liv & ~prev).sum())
            died = int((~liv & prev).sum())
            st = self.state(k, full=True)
            rows.append(dict(stage=s, n_sprout=n_sprout, born=born, died=died,
                             kseed_rel=getattr(self, "sprout_kseed_rel", np.nan),
                             clamped=int(getattr(self, "sprout_clamped", False)),
                             turnover=(born + died) / max(int(liv.sum()), 1),
                             nlive=int(liv.sum()), b1=self.b1(k),
                             kkt=self.kkt(k),
                             D=float(np.sum(self.net.l * st["q2"] / k)),
                             hyp=float((st["h"] > 0).mean()),
                             d_max=float(2 * (k[liv] ** 0.25).max()),
                             hier=float((k[liv] ** 0.25).max() /
                                        (k[liv] ** 0.25).mean())))
            prev = liv.copy()
        return dict(k=k, stages=rows)

    # ---------------------------------------------------------- solvers
    def relax(self, k0, T=1e9, rtol=1e-10, max_steps=200000, dt_max=1e3,
              tol=0.02, prune_every=50, prune_rel=1e-3):
        """Solver A: flujo proyectado integrado en x = log k.

        En coordenadas logaritmicas (la eleccion de la Ec. (B1) del paper A)
        una arista moribunda decae linealmente en x y no congela el paso: ese
        era el origen de la rigidez que hacia parar la integracion de v1 lejos
        del punto fijo, con el solver de punto fijo llegando a otro soporte.
        """
        k = self.project(np.clip(k0.copy(), self.floor(), self.kmax))
        t, rate = 0.0, np.inf
        n = 0
        for n in range(max_steps):
            f = self.F(k)
            liv = self.live(k)
            g = np.where(liv, f / np.maximum(k, 1e-300), 0.0)   # dx/dt
            rate = float(np.max(np.abs(g))) if liv.any() else 0.0
            if rate < rtol or t >= T:
                break
            step = min(dt_max, tol / max(rate, 1e-300), T - t)
            k = np.clip(k * np.exp(step * g), self.kmin, self.kmax)
            k = self.project(k)
            t += step
            if prune_every and n % prune_every == prune_every - 1:
                k, nk = self.kill(k, prune_rel)
                if nk:
                    k = self.project(k)
        k, _ = self.kill(k, prune_rel)
        k = self.project(k)
        return dict(k=k, t=t, rate=rate, steps=n)

    def solve_to_rest(self, k0, rounds=4, rtol=1e-8, tols=(2e-2, 5e-3, 1e-3, 2e-4),
                      **kw):
        """Relajacion con REFINAMIENTO DEL PASO, no con mas pasos.

        El integrador explicito se estanca a un residuo proporcional al tamano
        de paso relativo `tol`: con tol = 2e-2 el residuo KKT se queda en ~1e-3
        y no baja aunque se multipliquen los pasos por veinte, porque los modos
        rigidos oscilan con amplitud fijada por el paso (es el mismo modo de
        fallo que la auditoria del borrador encontro en el ciclo limite, visto
        ahora en el residuo en vez de en la trayectoria). La unica forma de
        converger es apretar el paso, que es tambien el protocolo del paper A
        (reduccion del tope delta).

        Devuelve el historial por ronda, de modo que la convergencia se LEE,
        no se supone: si kkt no baja al apretar el paso, el estado no es un
        punto fijo y Theta no debe reportarse sobre el.
        """
        k = k0.copy()
        base = kw.pop("max_steps", 200000)
        hist = []
        # fase 1: paso grueso hasta que el SOPORTE deje de cambiar
        for r in range(rounds):
            nd = int(self.dead.sum())
            out = self.relax(k, rtol=rtol, tol=tols[0], max_steps=base, **kw)
            k = out["k"]
            hist.append(dict(phase="soporte", round=r, tol=tols[0], t=out["t"],
                             rate=out["rate"], kkt=self.kkt(k),
                             nlive=int(self.live(k).sum()),
                             dead=int(self.dead.sum())))
            if int(self.dead.sum()) == nd and out["rate"] < 1e-5:
                break
        # fase 2: refinamiento del paso a soporte fijo. El numero de pasos crece
        # a soporte fijo.
        for tol in tols[1:]:
            # partiendo ya del punto fijo aproximado, apretar el paso converge
            # geometricamente en pocos cientos de pasos: no hace falta escalar
            # el presupuesto como 1/tol (hacerlo multiplica el coste por 100 sin
            # ganancia).
            ms = base
            out = self.relax(k, rtol=rtol, tol=tol, max_steps=ms, **kw)
            k = out["k"]
            hist.append(dict(phase="refina", tol=tol, t=out["t"],
                             rate=out["rate"], kkt=self.kkt(k),
                             nlive=int(self.live(k).sum()),
                             dead=int(self.dead.sum())))
            if out["rate"] < rtol:
                break
        return dict(k=k, hist=hist, rate=out["rate"], kkt=self.kkt(k))

    def newton(self, k0, iters=200, tol=1e-10, prune_rel=1e-3, verbose=False):
        """Solver B: Newton amortiguado sobre F=0 en x = log k, con el
        jacobiano analitico, pseudo-inversa (la direccion de escalado uniforme
        es singular por construccion: la reproyeccion la anula) y busqueda de
        linea sobre ||F||. Comparte con el solver A exactamente la misma
        politica de poda, presupuesto y muerte absorbente.
        """
        k = self.project(np.clip(k0.copy(), self.floor(), self.kmax))
        res = np.inf
        it = 0
        for it in range(iters):
            f = self.F(k)
            liv = self.live(k)
            if liv.sum() < 2:
                break
            res = float(np.max(np.abs(f[liv]) / k[liv]))
            if res < tol:
                break
            J, _ = self.jacobian(k)
            idx = np.where(liv)[0]
            Jl = J[np.ix_(idx, idx)] * k[idx][None, :]      # dF/dlog k
            dx = np.linalg.lstsq(Jl, -f[idx], rcond=1e-10)[0]
            dx = np.clip(dx, -1.0, 1.0)
            best, bk = None, None
            for damp in (1.0, 0.5, 0.25, 0.1, 0.03):
                kn = k.copy()
                kn[idx] = np.clip(k[idx] * np.exp(damp * dx), self.kmin, self.kmax[idx])
                kn = self.project(kn)
                lv = self.live(kn)
                if not lv.any():
                    continue
                r = float(np.max(np.abs(self.F(kn)[lv]) / kn[lv]))
                if best is None or r < best:
                    best, bk = r, kn
                if r < res:
                    break
            if bk is None or best >= res * (1 - 1e-12):
                break
            k, res = bk, best
            k, _ = self.kill(k, prune_rel)
            k = self.project(k)
            if verbose:
                print(f"    newton {it:3d} res={res:.3e} live={int(self.live(k).sum())}")
        return dict(k=k, iters=it, res=res)

    # ----------------------------------------- solver C: optimizador estatico
    def minimize_D(self, k0, maxiter=4000, cut=1e-5, refine=True):
        """Solver C (solo lam = 0): minimizacion directa de la disipacion a
        presupuesto fijo con el protocolo de dos etapas del paper B
        (Ecs. 13-14): se optimiza la CUOTA DE RECURSO de cada arista en
        coordenadas softmax con L-BFGS-B, se truncan las cuotas por debajo de
        `cut` y se refina sobre el soporte restante.

        Es un camino independiente de la dinamica de adaptacion, de modo que el
        acuerdo entre este y `relax` es una reconciliacion real y no dos
        implementaciones del mismo lazo.
        """
        from scipy.optimize import minimize
        if self.lam != 0.0:
            raise ValueError("minimize_D solo vale en el regimen reciproco")
        n, g, V0 = self.net, self.gamma, self.V0
        free = np.where(self.free)[0]
        l = n.l[free]

        def k_of(share, mask):
            k = np.full(n.E, self.kmin)
            if self.host.any():
                k[self.host] = self.host_floor if self.host_floor else self.kmin
            kk = np.zeros(len(free))
            kk[mask] = (V0 * share / l[mask]) ** (1.0 / g)
            k[free] = np.maximum(kk, self.kmin)
            return k

        def obj(x, mask):
            e = np.exp(x - x.max())
            s = e / e.sum()
            k = k_of(s, mask)
            st = self.state(k, full=False)
            D = float(np.sum(n.l * st["q2"] / k))
            dDdk = -n.l * st["q2"] / k ** 2
            kf = k[free][mask]
            dkds = (1.0 / g) * (V0 / l[mask]) ** (1.0 / g) * s ** (1.0 / g - 1.0)
            gs = dDdk[free][mask] * dkds
            gx = s * (gs - float(np.dot(s, gs)))
            return D, gx

        share0 = n.l[free] * np.maximum(k0[free], self.kmin) ** g
        share0 = share0 / share0.sum()
        mask = np.ones(len(free), bool)
        x = np.log(np.maximum(share0, 1e-12))
        r = minimize(obj, x, args=(mask,), jac=True, method="L-BFGS-B",
                     options=dict(maxiter=maxiter, maxfun=4 * maxiter))
        e = np.exp(r.x - r.x.max()); s = e / e.sum()
        if refine:
            mask = s > cut
            if mask.sum() >= 2:
                s2 = s[mask] / s[mask].sum()
                r2 = minimize(obj, np.log(s2), args=(mask,), jac=True,
                              method="L-BFGS-B", options=dict(maxiter=maxiter))
                e2 = np.exp(r2.x - r2.x.max()); s = np.zeros(len(free))
                s[mask] = e2 / e2.sum()
                r = r2
        full = np.zeros(len(free), bool); full[s > 0] = True
        k = k_of(s[full] / max(s[full].sum(), 1e-300), full)
        self.dead = self.free & (k <= self.kmin * (1 + 1e-9))
        return dict(k=k, D=float(r.fun), nit=int(r.nit), ok=bool(r.success))

    # ---------------------------------------------------- prueba dinamica
    def perturb_decay(self, k, amp=0.02, T=400.0, dt_max=0.05, seed=0, npts=60):
        """La prueba que zanja: ante desacuerdo entre espectro e integracion,
        gana la integracion convergida. Devuelve la tasa de decaimiento."""
        rng = np.random.default_rng(seed)
        liv = self.live(k)
        kp = k.copy()
        kp[liv] = k[liv] * (1.0 + amp * rng.standard_normal(liv.sum()))
        kp = self.project(np.clip(kp, self.floor(), self.kmax))
        ts, ds = [], []
        t = 0.0
        while t < T:
            f = self.F(kp)
            rate = float(np.max(np.abs(f) / np.maximum(kp, 1e-6)))
            step = min(dt_max, 0.005 / max(rate, 1e-300), T - t)
            kp = self.project(np.clip(kp + step * f, self.floor(), self.kmax))
            t += step
            ts.append(t)
            ds.append(float(np.linalg.norm((kp - k)[liv] / k[liv])))
        ts, ds = np.array(ts), np.array(ds)
        sel = (ds > 0) & (ts > 0.1 * T)
        rate = np.nan
        if sel.sum() > 5:
            rate = float(np.polyfit(ts[sel], np.log(ds[sel]), 1)[0])
        return dict(t=ts, d=ds, rate=rate, monotone=bool(np.all(np.diff(ds[sel]) <= 1e-12)) if sel.sum() > 5 else False)


# ------------------------------------------------------------ diagnosticos
def murray_exponent(model, k):
    """p en k ~ |Q|^p, y x = 2 + b = 2(1+gamma) a partir de el."""
    st = model.state(k, full=False)
    liv = model.live(k) & model.free
    q, kk = np.sqrt(st["q2"])[liv], k[liv]
    sel = (q > 1e-12) & (kk > model.kmin * 10)
    if sel.sum() < 5:
        return dict(p=np.nan, x=np.nan, n=int(sel.sum()))
    p = float(np.polyfit(np.log(q[sel]), np.log(kk[sel]), 1)[0])
    if model.c_wall:
        # Con coste inhomogeneo no existe exponente de bifurcacion universal
        # (Marchesi, arXiv:2603.13687: la homogeneidad es necesaria y suficiente).
        # Se devuelve el ajuste, pero NO una prediccion teorica.
        return dict(p=p, x=4.0 / p, n=int(sel.sum()), p_teo=np.nan, x_teo=np.nan,
                    homogeneo=False)
    return dict(p=p, x=4.0 / p, n=int(sel.sum()), p_teo=2.0 / (1 + model.gamma),
                x_teo=2.0 + 2 * model.gamma, homogeneo=True)


def morphology(model, k):
    st = model.state(k, full=True)
    liv = model.live(k)
    r = k[liv] ** 0.25
    return dict(nlive=int(liv.sum()), b1=model.b1(k),
                d_max=float(2 * r.max()), d_mean=float(2 * r.mean()),
                hier=float(r.max() / r.mean()),
                hyp=st.get("hyp", np.nan), mbar=st.get("mbar", np.nan),
                O2=float(st["O"].mean()) if "O" in st else np.nan,
                V_free=float(np.sum(model.net.l[model.free & liv] *
                                    model.g_cost(k[model.free & liv]))))
