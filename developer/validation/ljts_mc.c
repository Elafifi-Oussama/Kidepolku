/* Metropolis Monte Carlo for the Lennard-Jones fluid truncated and shifted at rc.
 * Reduced units (sigma = epsilon = kB = 1). It shares no code with Kidepolku or
 * with any molecular dynamics engine, so it has no timestep and no thermostat.
 *
 * NVT:  ljts_mc N density T rc sweeps seed
 * NPT:  ljts_mc N density T rc sweeps seed pressure
 * Prints one line per block: U/N, configurational pressure W/(3V), density.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static uint64_t s[4];
static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static double uniform(void) { /* xoshiro256** by Blackman and Vigna, public domain */
    uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return (r >> 11) * 0x1.0p-53;
}
static double rc2, shift, *x, *y, *z; /* coordinates stay inside [0, side) */
static int n;

static void range(int from, int to, const double *p, double side, double *u, double *w) {
    double e = 0, v = 0, h = side / 2, X = p[0], Y = p[1], Z = p[2];
    for (int j = from; j < to; j++) { /* no branches, so the compiler can vectorise */
        double a = X - x[j], b = Y - y[j], c = Z - z[j];
        a -= a > h ? side : 0; a += a < -h ? side : 0;
        b -= b > h ? side : 0; b += b < -h ? side : 0;
        c -= c > h ? side : 0; c += c < -h ? side : 0;
        double r2 = a * a + b * b + c * c, i2 = 1 / r2, q = i2 * i2 * i2;
        double in = r2 < rc2 ? 1.0 : 0.0;
        e += in * (4 * q * (q - 1) - shift);
        v += in * (24 * q * (2 * q - 1));
    }
    *u += e; *w += v;
}
static void pairs(int i, const double *p, double side, double *u, double *w) {
    *u = *w = 0;
    range(0, i, p, side, u, w);
    range(i + 1, n, p, side, u, w);
}
static void total(double side, double *u, double *w) {
    double e = 0, v = 0, a, b;
    for (int i = 0; i < n; i++) {
        double p[3] = {x[i], y[i], z[i]};
        pairs(i, p, side, &a, &b); e += a; v += b;
    }
    *u = e / 2; *w = v / 2;
}
int main(int argc, char **argv) {
    if (argc < 7) return 2;
    n = atoi(argv[1]);
    double density = atof(argv[2]), t = atof(argv[3]), rc = atof(argv[4]);
    long sweeps = atol(argv[5]), warm = sweeps / 5, block = (sweeps - warm) / 40;
    uint64_t key = strtoull(argv[6], 0, 10);
    double p0 = argc > 7 ? atof(argv[7]) : -1;
    for (int i = 0; i < 4; i++) { /* splitmix64 seeding */
        key += 0x9e3779b97f4a7c15ULL; uint64_t k = key;
        k = (k ^ (k >> 30)) * 0xbf58476d1ce4e5b9ULL; k = (k ^ (k >> 27)) * 0x94d049bb133111ebULL;
        s[i] = k ^ (k >> 31);
    }
    rc2 = rc * rc; double q = 1 / (rc2 * rc2 * rc2); shift = 4 * q * (q - 1);
    double side = cbrt(n / density); int m = (int)ceil(cbrt(n) - 1e-9);
    x = malloc(3 * n * sizeof *x); y = x + n; z = y + n;
    for (int i = 0; i < n; i++) {
        x[i] = (i % m + .5) * side / m; y[i] = (i / m % m + .5) * side / m;
        z[i] = (i / m / m + .5) * side / m;
    }
    double u, w, step = 0.15, vstep = 0.02; total(side, &u, &w);
    long tried = 0, kept = 0, vtried = 0, vkept = 0; double su = 0, sw = 0, sd = 0; long c = 0;
    for (long k = 0; k < sweeps; k++) {
        for (int a = 0; a < n; a++) {
            int i = (int)(uniform() * n);
            double o[3] = {x[i], y[i], z[i]}, p[3], e0, w0, e1, w1;
            for (int d = 0; d < 3; d++) {
                p[d] = o[d] + step * (uniform() - .5) * 2;
                p[d] -= side * floor(p[d] / side);
            }
            pairs(i, o, side, &e0, &w0); pairs(i, p, side, &e1, &w1); tried++;
            if (e1 <= e0 || uniform() < exp((e0 - e1) / t)) {
                u += e1 - e0; w += w1 - w0; kept++;
                x[i] = p[0]; y[i] = p[1]; z[i] = p[2];
            }
        }
        if (p0 >= 0) { /* one isotropic step in ln V per sweep */
            double old = side, v0 = side * side * side, v1 = v0 * exp(vstep * (uniform() - .5) * 2), u1, w1;
            double f = cbrt(v1 / v0); side = old * f; vtried++;
            if (side > 2 * rc) {
                for (int i = 0; i < 3 * n; i++) x[i] *= f;
                total(side, &u1, &w1);
                if (log(uniform()) < -(u1 - u + p0 * (v1 - v0)) / t + (n + 1) * log(v1 / v0)) { u = u1; w = w1; vkept++; }
                else { for (int i = 0; i < 3 * n; i++) x[i] /= f; side = old; }
            } else side = old;
        }
        if (k % 100 == 99) {
            total(side, &u, &w); /* remove accumulated rounding */
            if (k < warm) { /* tune only before sampling, which keeps detailed balance */
                step *= kept > .4 * tried ? 1.05 : .95; if (step > side / 2) step = side / 2;
                if (vtried) vstep *= vkept > .4 * vtried ? 1.05 : .95;
                tried = kept = vtried = vkept = 0;
            }
        }
        if (k >= warm) {
            double v = side * side * side; su += u / n; sw += w / (3 * v); sd += n / v; c++;
            if (c == block) { printf("%.10g %.10g %.10g\n", su / c, sw / c, sd / c); su = sw = sd = 0; c = 0; }
        }
    }
    return 0;
}
