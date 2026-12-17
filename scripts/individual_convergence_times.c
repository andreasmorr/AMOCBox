/*
 * individual_convergence_times.c -- per-initial-condition convergence times of the
 * 3-box model on the 100 x 100 resilience grid (SI convergence-time figure).
 *
 * The Julia sweep (src/resilience_sweep.jl, Attractors.jl 2.0.5) stores only the
 * mean, median and maximum of the convergence times. This kernel repeats the
 * BasinMapProximity mapping for every grid point so that the full distribution
 * can be shown:
 *   - right-hand side amoc_rule of src/used_dynamical_systems.jl, parameters
 *     p(t) = p1x + t (p2x - p1x);
 *   - grid: range(c - 0.2, c + 0.2; length = 100) per axis around the refined
 *     on-state fixed point c, S_N varying fastest (attractor_centered_grid);
 *   - checks every Delta t = 1 yr (stop_at_Δt = true): the first year in which
 *     the Euclidean distance to a refined fixed point is < eps = 0.005 model
 *     units (0.05 g/kg) is the convergence time; label -1 after `cutoff` years.
 * Integration: classical RK4 with h = 1/8 yr (the slowest/fastest rates are
 * ~1e-4 to ~0.05 per yr); a step across the switching line q = 0 is repeated
 * with 64 substeps. Julia used Rosenbrock23 at tolerances 1e-7, so individual
 * entry years can differ by one year where a trajectory grazes the threshold;
 * the Python driver checks labels and summary statistics against the Julia run.
 *
 * Input (stdin), one line per continuation step:
 *     t_param  on_SN on_ST  off_SN off_ST  cutoff_years
 * Output (stdout, binary): per step 10000 int32 labels, then 10000 int32 times.
 *
 * Build: gcc -O3 -march=native -fopenmp -o ict individual_convergence_times.c -lm
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define NP 23
static const double P1[NP] = {0.0, 0.3261e17, 0.7777e17, 0.8897e17, 2.2020e17, 8.6490e17,
    0.034427, 0.034668, 0.034538, 0.384e6, -0.723e6, 0.12, 790.0, 0.035, 4.773, 2.650,
    5.456e6, 5.447e6, 2.79e7, 0.39, 5.5e-8, 100 * 3.15e7, 4.4463e16};
static const double P2[NP] = {0.0, 0.3683e17, 0.5418e17, 0.6097e17, 1.4860e17, 9.9250e17,
    0.034427, 0.034668, 0.034538, 0.486e6, -0.997e6, 0.12, 790.0, 0.035, 7.919, 3.870,
    1.762e6, 1.872e6, 1.62e7, 0.36, 22e-8, 100 * 3.15e7, 4.4735e16};

#define GRID 100
#define DELTA 0.2
#define EPS 0.005
#define H 0.125
#define SUB 8          /* RK4 steps per year */
#define FINE 64        /* substeps for a step across q = 0 */

typedef struct { double p[NP]; } Par;

static inline double qflow(const double *s, const Par *P) {
    const double *p = P->p;
    double S_S = 100 * (p[6] - p[13]);
    return p[18] * (p[11] * (p[14] - p[15]) + p[12] * (s[0] - S_S) / 100) / (1 + p[18] * p[11] * p[20]);
}

static inline void rhs(const double *s, const Par *P, double *ds) {
    const double *p = P->p;
    double V_N = p[1], V_T = p[2], V_S = p[3], V_IP = p[4], V_B = p[5];
    double S_0 = p[13], K_N = p[16], K_S = p[17], g = p[19], Y = p[21], C = p[22];
    double F_N = p[9] + 0.1311e6 * p[0], F_T = p[10] + 0.6961e6 * p[0];
    double S_S = 100 * (p[6] - S_0), S_B = 100 * (p[8] - S_0);
    double S_N = s[0], S_T = s[1];
    double S_IP = 100 * (C - (V_N * S_N + V_T * S_T + V_S * S_S + V_B * S_B) / 100
                         - S_0 * (V_N + V_T + V_S + V_IP + V_B)) / V_IP;
    double q = qflow(s, P);
    if (q >= 0) {
        ds[0] = Y / V_N * (q * (S_T - S_N) / 100 + K_N * (S_T - S_N) / 100 - F_N * S_0);
        ds[1] = Y / V_T * (q * (g * S_S + (1 - g) * S_IP - S_T) / 100 + K_S * (S_S - S_T) / 100
                           + K_N * (S_N - S_T) / 100 - F_T * S_0);
    } else {
        ds[0] = Y / V_N * (-q * (S_B - S_N) / 100 + K_N * (S_T - S_N) / 100 - F_N * S_0);
        ds[1] = Y / V_T * (-q * (S_N - S_T) / 100 + K_S * (S_S - S_T) / 100
                           + K_N * (S_N - S_T) / 100 - F_T * S_0);
    }
}

static inline void rk4(double *s, const Par *P, double h) {
    double k1[2], k2[2], k3[2], k4[2], t[2];
    rhs(s, P, k1);
    t[0] = s[0] + 0.5 * h * k1[0]; t[1] = s[1] + 0.5 * h * k1[1]; rhs(t, P, k2);
    t[0] = s[0] + 0.5 * h * k2[0]; t[1] = s[1] + 0.5 * h * k2[1]; rhs(t, P, k3);
    t[0] = s[0] + h * k3[0];       t[1] = s[1] + h * k3[1];       rhs(t, P, k4);
    s[0] += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
    s[1] += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
}

static void step(double *s, const Par *P, double h) {
    double trial[2] = {s[0], s[1]};
    rk4(trial, P, h);
    if ((qflow(s, P) >= 0) != (qflow(trial, P) >= 0)) {
        for (int k = 0; k < FINE; k++) rk4(s, P, h / FINE);
    } else {
        s[0] = trial[0]; s[1] = trial[1];
    }
}

int main(void) {
    double tp, on[2], off[2];
    long cutoff;
    static int32_t lab[GRID * GRID], tim[GRID * GRID];
    while (scanf("%lf %lf %lf %lf %lf %ld", &tp, &on[0], &on[1], &off[0], &off[1], &cutoff) == 6) {
        Par P;
        for (int i = 0; i < NP; i++) P.p[i] = P1[i] + tp * (P2[i] - P1[i]);
        #pragma omp parallel for schedule(dynamic, 16)
        for (int k = 0; k < GRID * GRID; k++) {
            int ix = k % GRID, iy = k / GRID;   /* S_N varies fastest */
            double s[2];
            s[0] = on[0] - DELTA + 2 * DELTA * ix / (GRID - 1);
            s[1] = on[1] - DELTA + 2 * DELTA * iy / (GRID - 1);
            int32_t label = -1, t_conv = -1;
            for (long year = 1; year <= cutoff; year++) {
                for (int j = 0; j < SUB; j++) step(s, &P, H);
                double d_on = hypot(s[0] - on[0], s[1] - on[1]);
                double d_off = hypot(s[0] - off[0], s[1] - off[1]);
                if (d_on < EPS) { label = 1; t_conv = (int32_t)year; break; }
                if (d_off < EPS) { label = 2; t_conv = (int32_t)year; break; }
            }
            lab[k] = label; tim[k] = t_conv;
        }
        fwrite(lab, sizeof(int32_t), GRID * GRID, stdout);
        fwrite(tim, sizeof(int32_t), GRID * GRID, stdout);
        fflush(stdout);
    }
    return 0;
}
