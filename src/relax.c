/* Relaxation of an adapting flow network; same algorithm as bound.relax_py.
   gcc -O3 -march=native -shared -fPIC relax.c -o _relax.so -lm            */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* one stage at fixed cfl; returns the number of steps done. F: n x nf (row major), node 0
   grounded. A local signal adds to the shear drive:
   sig * k^-eta, or sig / (1 + (k/ks)^eta) when ks > 0.
   mu < 0: fixed budget V0. we >= 0: stop when edge we closes or passes wstop. */
int relax(int n, int m, const int *u, const int *v, const double *l, double g, int nf,
          const double *F, double *k, double V0, double mu, double cfl, double tol, int ns,
          double kclose, int we, double wstop, double sig, double eta, double ks,
          double *res)
{
    int N = n - 1, it;
    double *A = malloc(sizeof(double) * N * N), *P = malloc(sizeof(double) * n * nf);
    double *w = malloc(sizeof(double) * m), *G = malloc(sizeof(double) * m);
    for (it = 0; it < ns; it++) {
        memset(A, 0, sizeof(double) * N * N);
        for (int e = 0; e < m; e++) if (k[e] > 0) {
            double c = k[e] / l[e];
            int a = u[e] - 1, b = v[e] - 1;
            if (a >= 0) A[a * N + a] += c;
            if (b >= 0) A[b * N + b] += c;
            if (a >= 0 && b >= 0) { if (a > b) A[a * N + b] -= c; else A[b * N + a] -= c; }
        }
        for (int i = 0; i < N; i++) {                      /* A = L L^T, row oriented */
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
            double *Pi = P + (i + 1) * nf;
            for (int j = 0; j < i; j++) {
                double c = A[i * N + j], *Pj = P + (j + 1) * nf;
                if (c != 0) for (int q = 0; q < nf; q++) Pi[q] -= c * Pj[q];
            }
            double d = 1 / A[i * N + i];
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
        double a = 0, b = 0, mm = mu, kmax = 0, rmax = 0;
        for (int e = 0; e < m; e++) if (k[e] > 0) {
            double s = 0, *x = P + u[e] * nf, *y = P + v[e] * nf;
            for (int q = 0; q < nf; q++) s += (x[q] - y[q]) * (x[q] - y[q]);
            G[e] = s / (l[e] * l[e]);
            if (sig > 0) G[e] += ks > 0 ? sig / (1 + pow(k[e] / ks, eta)) : sig * pow(k[e], -eta);
            w[e] = g * pow(k[e], g - 1);
            a += l[e] * w[e] * G[e];
            b += l[e] * w[e] * w[e];
        }
        if (mu < 0) mm = a / b;
        for (int e = 0; e < m; e++) if (k[e] > 0) {
            double r = (G[e] - mm * w[e]) / (G[e] + mm * w[e]);
            if (fabs(r) > rmax) rmax = fabs(r);
            G[e] = r;
        }
        *res = rmax;
        if (rmax < tol) break;
        for (int e = 0; e < m; e++) if (k[e] > 0) {
            k[e] *= exp(2 * cfl * G[e]);
            if (k[e] > kmax) kmax = k[e];
        }
        double V = 0;
        for (int e = 0; e < m; e++) if (k[e] > 0) {
            if (k[e] < kclose * kmax) k[e] = 0; else V += l[e] * pow(k[e], g);
        }
        if (mu < 0) {
            double f = pow(V0 / V, 1 / g);
            for (int e = 0; e < m; e++) k[e] *= f;
        }
        if (we >= 0 && (k[we] == 0 || k[we] > wstop)) { it = -1 - it; break; }
    }
    free(A); free(P); free(w); free(G);
    return it;
}
