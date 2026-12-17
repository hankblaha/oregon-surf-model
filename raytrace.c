/* Backward wave ray tracer (depth refraction, linear dispersion).
 *
 * From each spot's lineup, rays are launched in every direction (0.1 deg apart) and
 * traced backwards out to deep water. Each ray records the deep-water direction the
 * wave must come FROM to arrive at the spot along that ray, or "blocked" if it runs
 * into land. Spectral wave energy is conserved along rays (Longuet-Higgins 1957), so
 * the refraction energy factor for a deep-water directional spread D(theta0) is
 *      Kr^2 = sum_over_rays D(theta0(phi)) * (c0 / c_spot) * dphi
 * which refraction.py evaluates. Shoaling is left to the breaker formula.
 *
 * Usage: raytrace <grid.bin> <spots.txt> <out.bin>
 *   grid.bin : int32 ny, int32 nx, float64 dx_m, float64 dy_m, then float32 elevation (m, +up, NaN = no data)
 *              row 0 = north edge; NaN cells are beyond survey coverage offshore and treated as deep.
 *   spots.txt: N, then N lines "x_m y_m" (from the grid's west / north edge; y positive south)
 *   out.bin  : float32 [N][NP][NPHI+1]: deep-water FROM direction per ray (deg, -1 = blocked),
 *              last value = c0 / c_spot.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define G 9.81
static const float PERIODS[] = {7, 9, 11, 13, 15, 17, 19};
#define NP 7
#define NPHI 3600
#define STEP 10.0
#define HLAND 0.5
#define HDEEP 250.0
#define DEEPC 300.0

static int ny, nx; static double dx, dy;
static float *z, *c; static unsigned char *land;

static double wavenumber(double w, double h) {
    double k = w * w / G;
    if (h <= 0) return k;
    if (k * h < 1) k = w / sqrt(G * h);
    for (int i = 0; i < 40; i++) {
        double t = tanh(k * h), f = G * k * t - w * w, df = G * t + G * k * h * (1 - t * t);
        double d = f / df; k -= d; if (fabs(d) < 1e-12 * k) break;
    }
    return k;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: raytrace grid.bin spots.txt out.bin\n"); return 1; }
    FILE *f = fopen(argv[1], "rb");
    if (fread(&ny, 4, 1, f) + fread(&nx, 4, 1, f) + fread(&dx, 8, 1, f) + fread(&dy, 8, 1, f) != 4) return 2;
    size_t n = (size_t)ny * nx;
    z = malloc(4 * n); if (fread(z, 4, n, f) != n) return 2; fclose(f);
    FILE *fs = fopen(argv[2], "r"); int ns; if (fscanf(fs, "%d", &ns) != 1) return 2;
    double *sx = malloc(8 * ns), *sy = malloc(8 * ns);
    for (int i = 0; i < ns; i++) if (fscanf(fs, "%lf %lf", &sx[i], &sy[i]) != 2) return 2;
    fclose(fs);
    c = malloc(4 * n); land = malloc(n);
    float *out = malloc(sizeof(float) * ns * NP * (NPHI + 1));
    for (int p = 0; p < NP; p++) {
        double w = 2 * M_PI / PERIODS[p], c0 = w / wavenumber(w, 1e5);
        for (size_t i = 0; i < n; i++) {
            float e = z[i];
            if (isnan(e)) { c[i] = (float)(w / wavenumber(w, DEEPC)); land[i] = 0; }
            else if (e > -HLAND) { c[i] = 0; land[i] = 1; }
            else { double h = -e; if (h > DEEPC) h = DEEPC; c[i] = (float)(w / wavenumber(w, h)); land[i] = 0; }
        }
        for (int s = 0; s < ns; s++) {
            float *o = out + ((size_t)s * NP + p) * (NPHI + 1);
            double cs = 0;
            for (int r = 0; r < NPHI; r++) {
                double from = r * 360.0 / NPHI;                /* wave arrives FROM this direction */
                double a = atan2(-cos(from * M_PI / 180), sin(from * M_PI / 180));  /* back-ray heading, grid coords */
                double x = sx[s], y = sy[s], cc = 0; int res = -1;
                for (int it = 0; it < 40000; it++) {
                    double gx = x / dx - 0.5, gy = y / dy - 0.5;
                    int i0 = (int)floor(gx), j0 = (int)floor(gy);
                    if (i0 < 0 || j0 < 0 || i0 >= nx - 1 || j0 >= ny - 1) { res = -2; break; }
                    double fx = gx - i0, fy = gy - j0;
                    size_t k00 = (size_t)j0 * nx + i0, k10 = k00 + 1, k01 = k00 + nx, k11 = k01 + 1;
                    if (land[k00] + land[k10] + land[k01] + land[k11] >= 2) { res = -1; break; }
                    double c00 = c[k00], c10 = c[k10], c01 = c[k01], c11 = c[k11];
                    if (land[k00]) c00 = (c10 + c01) / 2;
                    if (land[k10]) c10 = (c00 + c11) / 2;
                    if (land[k01]) c01 = (c00 + c11) / 2;
                    if (land[k11]) c11 = (c10 + c01) / 2;
                    cc = (1 - fx) * (1 - fy) * c00 + fx * (1 - fy) * c10 + (1 - fx) * fy * c01 + fx * fy * c11;
                    if (it == 0 && r == 0) cs = cc;
                    float e = z[k00]; double h = isnan(e) ? 1e9 : -e;
                    if (h > HDEEP) { res = -2; break; }
                    double dcx = ((1 - fy) * (c10 - c00) + fy * (c11 - c01)) / dx;
                    double dcy = ((1 - fx) * (c01 - c00) + fx * (c11 - c10)) / dy;
                    a += STEP * (dcx * sin(a) - dcy * cos(a)) / cc;
                    x += STEP * cos(a); y += STEP * sin(a);
                }
                if (res == -2) {
                    /* finish refraction to deep water assuming shore-parallel offshore contours (normal = west) */
                    double head = fmod(atan2(cos(a), -sin(a)) * 180 / M_PI + 360, 360);   /* FROM bearing */
                    double inc = (head - 270) * M_PI / 180;
                    double sn = sin(inc) * c0 / (cc > 0 ? cc : c0);
                    if (fabs(inc) >= M_PI / 2) sn = sin(inc);                            /* heading landward: leave as is */
                    if (sn > 1) sn = 1;
                    if (sn < -1) sn = -1;
                    o[r] = (float)fmod(270 + asin(sn) * 180 / M_PI + 360, 360);
                } else o[r] = -1;
            }
            o[NPHI] = (float)(c0 / (cs > 0 ? cs : c0));
        }
        fprintf(stderr, "period %g done\n", PERIODS[p]);
    }
    FILE *fo = fopen(argv[3], "wb"); fwrite(out, 4, (size_t)ns * NP * (NPHI + 1), fo); fclose(fo);
    return 0;
}
