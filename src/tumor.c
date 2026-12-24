/* Adaptation of a vessel network to shear and to a metabolic signal that depends on the flow
   of each vessel (form of Pries, Secomb and Gaehtgens 1998):
       S = S0 ln(1 + D / Q),   Q = rms flow of the vessel,  D = flow that its tissue demands.
   gcc -O3 -march=native -ffast-math -shared -fPIC tumor.c -o _tumor.so -lm */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* shear drive and signal at the state k; P is work space n x nf */
static void state(int n, int m, const int *u, const int *v, const double *l, int nf,
                  const double *F, const double *D, double S0, const double *k, double *A,
                  double *P, double *G, double *S)
{
    int N = n - 1;
    memset(A, 0, sizeof(double) * N * N);
    for (int e = 0; e < m; e++) if (k[e] > 0) {
        double c = k[e] / l[e];
        int a = u[e] - 1, b = v[e] - 1;
        if (a >= 0) A[a * N + a] += c;
        if (b >= 0) A[b * N + b] += c;
        if (a >= 0 && b >= 0) { if (a > b) A[a * N + b] -= c; else A[b * N + a] -= c; }
    }
    for (int i = 0; i < N; i++) {
        double *Ai = A + i * N;
        for (int j = 0; j <= i; j++) {
            double *Aj = A + j * N, s = Ai[j];
            for (int q = 0; q < j; q++) s -= Ai[q] * Aj[q];
            Ai[j] = (j < i) ? s / Aj[j] : sqrt(s);
        }
    }
    memcpy(P, F, sizeof(double) * n * nf);
    memset(P, 0, sizeof(double) * nf);
    for (int i = 0; i < N; i++) {
        double *Pi = P + (i + 1) * nf, d = 1 / A[i * N + i];
        for (int j = 0; j < i; j++) {
            double c = A[i * N + j], *Pj = P + (j + 1) * nf;
            if (c != 0) for (int q = 0; q < nf; q++) Pi[q] -= c * Pj[q];
        }
        for (int q = 0; q < nf; q++) Pi[q] *= d;
    }
    for (int i = N - 1; i >= 0; i--) {
        double *Pi = P + (i + 1) * nf, d = 1 / A[i * N + i];
        for (int q = 0; q < nf; q++) Pi[q] *= d;
        for (int j = 0; j < i; j++) {
            double c = A[i * N + j], *Pj = P + (j + 1) * nf;
            if (c != 0) for (int q = 0; q < nf; q++) Pj[q] -= c * Pi[q];
        }
    }
    for (int e = 0; e < m; e++) {
        double s = 0, *a = P + u[e] * nf, *b = P + v[e] * nf;
        for (int q = 0; q < nf; q++) s += (a[q] - b[q]) * (a[q] - b[q]);
        G[e] = s / (l[e] * l[e]);
        S[e] = k[e] > 0 && S0 > 0 ? S0 * log(1 + D[e] / (k[e] * sqrt(G[e]))) : 0;
    }
}

/* mu < 0: fixed budget V0; mu > 0: fixed price, with at most V0 of vessel cost. Returns the number of steps. */
int tumor(int n, int m, const int *u, const int *v, const double *l, double g, int nf,
          const double *F, const double *D, double S0,
          double *k, double V0, double mu, double cfl, double tol, int ns, double kclose,
          double *G, double *S, double *res)
{
    int N = n - 1, it, full = mu < 0;
    double *A = malloc(sizeof(double) * N * N), *P = malloc(sizeof(double) * n * nf);
    double *w = malloc(sizeof(double) * m);
    double kmin = 0;                         /* closing size, fixed by the initial state */
    for (int e = 0; e < m; e++) if (kclose * k[e] > kmin) kmin = kclose * k[e];
    for (it = 0; it <= ns; it++) {
        state(n, m, u, v, l, nf, F, D, S0, k, A, P, G, S);
        double a = 0, b = 0, mm = mu, rmax = 0, V = 0;
        for (int e = 0; e < m; e++) if (k[e] > 0) {
            w[e] = g * pow(k[e], g - 1);
            a += l[e] * w[e] * (G[e] + S[e]);
            b += l[e] * w[e] * w[e];
        }
        if (full && a / b > mu) mm = a / b; else full = 0;      /* leave the cap when it does not bind */
        for (int e = 0; e < m; e++) if (k[e] > 0) {
            double d = G[e] + S[e], r = (d - mm * w[e]) / (d + mm * w[e]);
            if (fabs(r) > rmax) rmax = fabs(r);
            w[e] = r;
        }
        *res = rmax;
        if (rmax < tol || it == ns) break;
        for (int e = 0; e < m; e++) if (k[e] > 0) k[e] *= exp(2 * cfl * w[e]);
        for (int e = 0; e < m; e++) if (k[e] > 0) {
            if (k[e] < kmin) k[e] = 0; else V += l[e] * pow(k[e], g);
        }
        if (V > V0 || mu < 0) full = 1;
        if (full) {
            double f = pow(V0 / V, 1 / g);
            for (int e = 0; e < m; e++) k[e] *= f;
        }
    }
    free(A); free(P); free(w);
    return it;
}
