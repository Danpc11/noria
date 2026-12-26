"""The open case of the factorisation, closed.

`factor.py` reduces the Jacobian with a metabolic signal to A = diag(theta) N
with N symmetric, and leaves open the case of theta of mixed sign with N
indefinite. This file settles it.

Split the vessels by the sign of theta,

    P = {e : theta_e > 0}   (signal-led),     Q = {e : theta_e < 0}   (shear-led).

THEOREM. Let A = diag(theta) N with N symmetric and no theta_e zero.

  (a) If Gamma A is stable for every positive diagonal Gamma, then
          N_PP <= 0   and   N_QQ >= 0                                   (D1)
      as quadratic forms.
  (b) If (D1) holds, no eigenvalue of Gamma A has positive real part, for any
      positive diagonal Gamma, and
          V(z) = 1/2 sum_e z_e^2 / (Gamma_e |theta_e|)
      does not increase along dz/dt = Gamma A z.
  (c) If (D1) holds, Gamma A fails to be stable for some Gamma exactly when
      there are real vectors u in ker N_PP and v in ker N_QQ, not both zero,
      with either N_PQ v = 0 and N_QP u = 0 (N is singular), or
          sign(N_PQ v) = sign(u)  and  sign(N_QP u) = sign(v)   entrywise. (D2)
      In particular strict inequalities in (D1) give stability for every Gamma.

PROOF. Order the vessels as (P, Q) and write Sigma = diag(I, -I). With
s = |Gamma theta|^(1/2), Gamma A is similar to

    Sigma s N s = [  s N_PP s    s N_PQ s ]  =  K - R,
                  [ -s N_QP s   -s N_QQ s ]

    K = [ 0, s N_PQ s ; -s N_QP s, 0 ]   skew,
    R = diag(-s N_PP s,  s N_QQ s)       symmetric.

(a) Put Gamma = 1 on a subset I of P and eps elsewhere. As eps -> 0 the
spectrum tends to that of theta_I N_II, similar to the symmetric matrix
theta_I^(1/2) N_II theta_I^(1/2), together with zeros. Stability for every eps
forces N_II <= 0. With I = P this is the first half of (D1); Q is the same with
the sign reversed.
(b) Under (D1) R >= 0, so for an eigenpair (mu, y) of K - R,
Re(mu) |y|^2 = -y* R y <= 0. In the original variables that is dV/dt <= 0.
(c) Re(mu) = 0 forces R y = 0, that is y = (s^-1 u, i s^-1 v) up to phase with
u in ker N_PP, v in ker N_QQ, and then K y = i omega y reads
N_PQ v = omega s_P^-2 u, N_QP u = omega s_Q^-2 v. Positive diagonals s_P, s_Q
and a real omega solving this exist exactly when omega = 0 with both sides
zero, or the signs agree entrywise.                                      QED

CONSEQUENCES.

  * (D1) is the whole P0 family. The signed principal minors of A are
    non-negative for every index set exactly when (D1) holds: inside P and
    inside Q they are the principal minors of -N_PP and N_QQ, and every mixed
    minor is det(R' - K') >= 0 automatically. So the conjecture of v1.5.0 is
    true up to the null set (D2), and false on it: the matrix

        A = [ -1 -1  1 ]
            [ -1 -1 -1 ]        theta = (+, +, -)
            [ -1  1  0 ]

    has every signed principal minor non-negative, one positive at each order
    (2, 2 and 4), and eigenvalues -2 and +-i sqrt(2). Random draws never land
    on (D2), which is why the search of `conjecture.py` found no disagreement.
  * The class is every Sigma-symmetric matrix. Any symmetric N is
    diag(delta) + M with M >= 0 (take delta below the lowest eigenvalue), so
    "diagonal plus positive semidefinite" adds no structure, and the theorem
    is about signature-symmetric matrices in general.
  * The three settled cases are special cases: P empty gives N > 0, Q empty
    gives N < 0, and a definite N with both P and Q non-empty violates (D1).
  * The coupling between signal-led and shear-led vessels enters Gamma A only
    through the skew matrix K. It rotates and does not grow or damp, so
    stability under every rate is decided inside each group separately.

Run: python src/dstable.py
"""

import itertools

import numpy as np


# --------------------------------------------------------------------------
# the criterion
# --------------------------------------------------------------------------

def blocks(theta, N):
    """Largest eigenvalue of N_PP and smallest of N_QQ (nan for an empty set)."""
    P, Q = theta > 0, theta < 0
    top = np.linalg.eigvalsh(N[np.ix_(P, P)]).max() if P.any() else np.nan
    bot = np.linalg.eigvalsh(N[np.ix_(Q, Q)]).min() if Q.any() else np.nan
    return top, bot


def d_stable(theta, N, tol=1e-10):
    """'stable', 'unstable' or 'marginal' for every-rate stability of diag(theta) N.

    'marginal' means (D1) holds with a zero eigenvalue in a block, where (D2)
    decides; the scale of the test is the largest |eigenvalue| of N.
    """
    top, bot = blocks(theta, N)
    scale = np.abs(np.linalg.eigvalsh(N)).max()
    top = -np.inf if np.isnan(top) else top / scale
    bot = np.inf if np.isnan(bot) else bot / scale
    if top > tol or bot < -tol:
        return "unstable"
    if top < -tol and bot > tol:
        return "stable"
    return "marginal"


def destabilising_rates(theta, N, eps=1e-6):
    """A rate vector that makes Gamma A unstable when (D1) fails."""
    P, Q = theta > 0, theta < 0
    top, bot = blocks(theta, N)
    g = np.full(len(theta), eps)
    worse_P = (0.0 if np.isnan(top) else top) >= (0.0 if np.isnan(bot) else -bot)
    g[P if worse_P else Q] = 1.0
    return g


def lyapunov_rate(theta, N, gamma):
    """Largest eigenvalue of the symmetric part of dV/dt; <= 0 under (D1)."""
    s = np.sqrt(np.abs(gamma * theta))
    S = np.sign(theta)[:, None] * (s[:, None] * N * s[None, :])
    return np.linalg.eigvalsh((S + S.T) / 2).max()


def worst_over_rates(A, tries=2000, seed=0, scale=5.0):
    rng = np.random.default_rng(seed)
    worst = np.linalg.eigvals(A).real.max()
    for _ in range(tries):
        g = np.exp(rng.uniform(-scale, scale, len(A)))
        worst = max(worst, np.linalg.eigvals(g[:, None] * A).real.max())
    return worst


def p0(A, tol=1e-10):
    """Every signed principal minor of A non-negative."""
    B = -A
    n = len(A)
    for k in range(1, n + 1):
        for I in itertools.combinations(range(n), k):
            sub = B[np.ix_(I, I)]
            if np.linalg.det(sub) < -tol * max(1.0, np.abs(sub).max() ** k):
                return False
    return True


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def draw(rng, n, biased):
    """A member of the open case: theta of mixed sign, N symmetric."""
    theta = rng.choice([-1.0, 1.0], n) * np.exp(rng.uniform(-1, 1, n))
    theta[0], theta[1] = abs(theta[0]), -abs(theta[1])
    X = rng.standard_normal((n, n))
    N = (X + X.T) / 2
    if biased:                              # push the blocks toward (D1)
        P = theta > 0
        shift = rng.uniform(0, 2) * np.abs(np.linalg.eigvalsh(N)).max()
        N = N - shift * np.diag(np.where(P, 1.0, -1.0))
    return theta, N


def main():
    print("Every-rate stability of A = diag(theta) N, theta of mixed sign")
    print("=" * 68)

    print("\n(1) the criterion against direct tests, 2000 matrices per size")
    print("    %-3s %-9s %-9s %-9s %-22s %-20s %s"
          % ("n", "stable", "unstable", "marginal", "stable: worst Re, dV/dt",
             "unstable: built rate", "P0 <=> (D1)"))
    for n in (3, 4, 5, 6, 7):
        rng = np.random.default_rng(n)
        cnt = dict(stable=0, unstable=0, marginal=0)
        worst_re, worst_v, built, p0_ok, p0_n = -np.inf, -np.inf, 0, 0, 0
        for i in range(2000):
            theta, N = draw(rng, n, biased=i % 2 == 0)
            A = theta[:, None] * N
            v = d_stable(theta, N)
            cnt[v] += 1
            if v == "stable":
                worst_re = max(worst_re, worst_over_rates(A, 150, i))
                for _ in range(20):
                    g = np.exp(rng.uniform(-5, 5, n))
                    worst_v = max(worst_v, lyapunov_rate(theta, N, g))
            elif v == "unstable":
                g = destabilising_rates(theta, N)
                built += np.linalg.eigvals(g[:, None] * A).real.max() > 0
            if n <= 6 and v != "marginal":
                p0_n += 1
                p0_ok += p0(A) == (v == "stable")
        print("    %-3d %-9d %-9d %-9d %-+10.2e %-+11.2e %5d of %-11d %s"
              % (n, cnt["stable"], cnt["unstable"], cnt["marginal"], worst_re, worst_v,
                 built, cnt["unstable"], "%d of %d" % (p0_ok, p0_n) if p0_n else "-"))
    print("    stable: no rate vector gives Re >= 0 and dV/dt < 0 for every rate tried;")
    print("    unstable: the rate vector of part (a) of the proof destabilises each one.")

    print("\n(2) the null set (D2): signed minors all pass, and the matrix is not stable")
    theta = np.array([1.0, 1.0, -1.0])
    N = np.array([[-1.0, -1.0, 1.0], [-1.0, -1.0, -1.0], [1.0, -1.0, 0.0]])
    A = theta[:, None] * N
    minors = {k: [round(float(np.linalg.det(-A[np.ix_(I, I)])), 12)
                  for I in itertools.combinations(range(3), k)] for k in (1, 2, 3)}
    print("    signed principal minors by order:", minors)
    print("    eigenvalues:", np.round(np.linalg.eigvals(A), 6))
    print("    criterion:", d_stable(theta, N), "| u = (1,-1) in ker N_PP, v = 1 in ker N_QQ,")
    print("    N_PQ v = (1,-1) = sign(u), N_QP u = 2 = sign(v): (D2) holds.")
    eps = 1e-3
    N2 = N - eps * np.diag([1.0, 1.0, -1.0])
    A2 = theta[:, None] * N2
    print("    after shifting the blocks by %.0e off the null set: %s, worst Re over rates %.2e"
          % (eps, d_stable(theta, N2), worst_over_rates(A2, 3000)))

    print("\n(3) 'diagonal plus positive semidefinite' is every symmetric matrix")
    rng = np.random.default_rng(0)
    X = rng.standard_normal((6, 6))
    N = (X + X.T) / 2
    delta = np.full(6, np.linalg.eigvalsh(N).min() - 1.0)
    print("    arbitrary symmetric N, delta = lambda_min - 1: min eig of N - diag(delta) = %.3f"
          % np.linalg.eigvalsh(N - np.diag(delta)).min())


if __name__ == "__main__":
    main()
