// Adapted from OpenMoM common.c and fm_EJ_fn.c. See OpenMoM-LICENSE.txt.
#include "OpenMoM.h"
#include <float.h>
#include <pthread.h>
#include <stddef.h>
#include <math.h>
#include <complex.h>
#include <stdbool.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define MOM_MAX_SINGULAR_TERMS 16

typedef struct {
    const double *w;
    const double (*Pts)[3];
} QuadRule;

typedef struct {
    unsigned int OrderObs;
    unsigned int OrderSrc;
    unsigned int NumTerms;
    QuadRule RuleObs;
    QuadRule RuleSrc;
    bool Default;
} IntSetting;

static const double w7[7] = {0.225000000000000, 0.132394152788506, 0.132394152788506,
                             0.132394152788506, 0.125939180544827, 0.125939180544827,
                             0.125939180544827};
static const double w4[4] = {-0.562500000000000, 0.520833333333333, 0.520833333333333,
                             0.520833333333333};
static const double w3[3] = {0.333333333333333, 0.333333333333333, 0.333333333333333};
static const double w1[1] = {1.000000000000000};

static const double QuadPoints7[7][3] = {{0.333333333333333, 0.333333333333333, 0.333333333333333},
                                         {0.059715871789770, 0.470142064105115, 0.470142064105115},
                                         {0.470142064105115, 0.059715871789770, 0.470142064105115},
                                         {0.470142064105115, 0.470142064105115, 0.059715871789770},
                                         {0.797426985353087, 0.101286507323456, 0.101286507323456},
                                         {0.101286507323456, 0.797426985353087, 0.101286507323456},
                                         {0.101286507323456, 0.101286507323456, 0.797426985353087}};
static const double QuadPoints4[4][3] = {{0.333333333333333, 0.333333333333333, 0.333333333333333},
                                         {0.600000000000000, 0.200000000000000, 0.200000000000000},
                                         {0.200000000000000, 0.600000000000000, 0.200000000000000},
                                         {0.200000000000000, 0.200000000000000, 0.600000000000000}};
static const double QuadPoints3[3][3] = {{0.666666666666667, 0.166666666666667, 0.166666666666667},
                                         {0.166666666666667, 0.666666666666667, 0.166666666666667},
                                         {0.166666666666667, 0.166666666666667, 0.666666666666667}};
static const double QuadPoints1[1][3] = {{0.333333333333333, 0.333333333333333, 0.333333333333333}};

// Composite rule: integrate each of the three centroid subtriangles with seven points.
static const double w21[21] = {0.07500000000000008,  0.044131384262835381, 0.044131384262835381,
                               0.044131384262835381, 0.041979726848275715, 0.041979726848275715,
                               0.041979726848275715, 0.07500000000000008,  0.044131384262835381,
                               0.044131384262835381, 0.044131384262835381, 0.041979726848275715,
                               0.041979726848275715, 0.041979726848275715, 0.07500000000000008,
                               0.044131384262835381, 0.044131384262835381, 0.044131384262835381,
                               0.041979726848275715, 0.041979726848275715, 0.041979726848275715};
static const double QuadPoints21[21][3] = {
    {0.44444444444444442, 0.44444444444444442, 0.1111111111111111},
    {0.21642989315814165, 0.6268560854734867, 0.15671402136837165},
    {0.6268560854734867, 0.21642989315814165, 0.15671402136837165},
    {0.49004735470170502, 0.49004735470170502, 0.019905290596589999},
    {0.83118915446090569, 0.13504867643127466, 0.033762169107818665},
    {0.13504867643127466, 0.83118915446090569, 0.033762169107818665},
    {0.36709550244115163, 0.36709550244115163, 0.26580899511769562},
    {0.1111111111111111, 0.44444444444444442, 0.44444444444444442},
    {0.15671402136837165, 0.21642989315814165, 0.6268560854734867},
    {0.15671402136837165, 0.6268560854734867, 0.21642989315814165},
    {0.019905290596589999, 0.49004735470170502, 0.49004735470170502},
    {0.033762169107818665, 0.83118915446090569, 0.13504867643127466},
    {0.033762169107818665, 0.13504867643127466, 0.83118915446090569},
    {0.26580899511769562, 0.36709550244115163, 0.36709550244115163},
    {0.44444444444444442, 0.1111111111111111, 0.44444444444444442},
    {0.6268560854734867, 0.15671402136837165, 0.21642989315814165},
    {0.21642989315814165, 0.15671402136837165, 0.6268560854734867},
    {0.49004735470170502, 0.019905290596589999, 0.49004735470170502},
    {0.13504867643127466, 0.033762169107818665, 0.83118915446090569},
    {0.83118915446090569, 0.033762169107818665, 0.13504867643127466},
    {0.36709550244115163, 0.26580899511769562, 0.36709550244115163}};

void crossProduct(const double a[3], const double b[3], double r[3]) {
    const double x = a[1] * b[2] - a[2] * b[1];
    const double y = a[2] * b[0] - a[0] * b[2];
    const double z = a[0] * b[1] - a[1] * b[0];
    r[0] = x;
    r[1] = y;
    r[2] = z;
}

double norm(const double v[]) {
    return hypot(hypot(v[0], v[1]), v[2]);
}

complex double G_dynamic(complex double k, double R, unsigned int L) {
    if (R < 0 || !isfinite(R) || L > MOM_MAX_SINGULAR_TERMS)
        return NAN;
    if (R == 0)
        return L ? -I * k / (4 * M_PI) : NAN;
    const complex double z = -I * k * R;
    if (L == 0)
        return cexp(z) / (4 * M_PI * R);
    if (cabs(z) <= 2.0) {
        /* Retain the non-subtracted Taylor terms directly. Forming
         * exp(z)-1 at small z would lose its real part to cancellation. */
        complex double t = -I * k, sum = t;
        for (unsigned int n = 2; n < 160; ++n) {
            t *= z / n;
            if ((n & 1u) || n >= 2 * L)
                sum += t;
            if (n > 2 * L + 4 && cabs(t) <= DBL_EPSILON * cabs(sum))
                break;
        }
        return sum / (4 * M_PI);
    }
    complex double t = 1.0, sum = t;
    for (unsigned int l = 1; l < L; ++l) {
        t *= z * z / ((double)(2 * l) * (2 * l - 1));
        sum += t;
    }
    return (cexp(z) - sum) / (4 * M_PI * R);
}

void LineRule(unsigned int n, double x[], double w[]) {
    for (unsigned int i = 0; i < (n + 1) / 2; ++i) {
        double z = cos(M_PI * ((double)i + 0.75) / ((double)n + 0.5)), derivative = 0.0;
        for (unsigned int iter = 0; iter < 40; ++iter) {
            double p0 = 1.0, p1 = z;
            for (unsigned int j = 2; j <= n; ++j) {
                double next = ((2.0 * j - 1.0) * z * p1 - (j - 1.0) * p0) / j;
                p0 = p1;
                p1 = next;
            }
            if (n == 1) {
                p0 = 1.0;
                p1 = z;
            }
            derivative = n * (z * p1 - p0) / (z * z - 1.0);
            double step = p1 / derivative;
            z -= step;
            if (fabs(step) < 3e-16)
                break;
        }
        /* Re-evaluate derivative at the final root. */
        double p0 = 1.0, p1 = z;
        for (unsigned int j = 2; j <= n; ++j) {
            double next = ((2.0 * j - 1.0) * z * p1 - (j - 1.0) * p0) / j;
            p0 = p1;
            p1 = next;
        }
        derivative = n * (z * p1 - p0) / (z * z - 1.0);
        x[i] = (1.0 - z) / 2.0;
        x[n - 1 - i] = (1.0 + z) / 2.0;
        w[i] = w[n - 1 - i] = 1.0 / ((1.0 - z * z) * derivative * derivative);
    }
}

// Higher orders for near interactions. Construct once, then read only.
static pthread_once_t RulesReady = PTHREAD_ONCE_INIT;
static double w64[64], QuadPoints64[64][3];
static double w144[144], QuadPoints144[144][3];
static double w256[256], QuadPoints256[256][3];
static double w576[576], QuadPoints576[576][3];
static double w192[192], QuadPoints192[192][3];
static double w768[768], QuadPoints768[768][3];
static double w1728[1728], QuadPoints1728[1728][3];

static void TriangleRule(unsigned int n, bool graded, double w[], double pts[][3]) {
    double x[24], weights[24];
    LineRule(n, x, weights);
    unsigned int j = 0;
    for (unsigned int edge = 0; edge < (graded ? 3u : 1u); edge++) {
        for (unsigned int a = 0; a < n; a++) {
            double u = x[a];
            for (unsigned int b = 0; b < n; b++, j++) {
                double v = x[b];
                if (graded) {
                    // Map three centroid fans with t = u^4 to resolve edge singularities.
                    double t = u * u * u * u;
                    pts[j][edge] = (1 - t) * (1 - v) + t / 3;
                    pts[j][(edge + 1) % 3] = (1 - t) * v + t / 3;
                    pts[j][(edge + 2) % 3] = t / 3;
                    w[j] = (8.0 / 3) * u * u * u * (1 - t) * weights[a] * weights[b];
                } else {
                    pts[j][0] = 1 - u;
                    pts[j][1] = u * (1 - v);
                    pts[j][2] = u * v;
                    w[j] = 2 * u * weights[a] * weights[b];
                }
            }
        }
    }
}

static void InitRules(void) {
    TriangleRule(8, false, w64, QuadPoints64);
    TriangleRule(12, false, w144, QuadPoints144);
    TriangleRule(16, false, w256, QuadPoints256);
    TriangleRule(24, false, w576, QuadPoints576);
    TriangleRule(8, true, w192, QuadPoints192);
    TriangleRule(16, true, w768, QuadPoints768);
    TriangleRule(24, true, w1728, QuadPoints1728);
}

static QuadRule SelectRule(unsigned int *n) {
    QuadRule q;
    switch (*n) {
    case 1:
        q.w = w1;
        q.Pts = QuadPoints1;
        break;
    case 3:
        q.w = w3;
        q.Pts = QuadPoints3;
        break;
    case 4:
        q.w = w4;
        q.Pts = QuadPoints4;
        break;
    case 7:
        q.w = w7;
        q.Pts = QuadPoints7;
        break;
    case 21:
        q.w = w21;
        q.Pts = QuadPoints21;
        break;
    case 64:
        q.w = w64;
        q.Pts = QuadPoints64;
        break;
    case 144:
        q.w = w144;
        q.Pts = QuadPoints144;
        break;
    case 192:
        q.w = w192;
        q.Pts = QuadPoints192;
        break;
    case 256:
        q.w = w256;
        q.Pts = QuadPoints256;
        break;
    case 576:
        q.w = w576;
        q.Pts = QuadPoints576;
        break;
    case 768:
        q.w = w768;
        q.Pts = QuadPoints768;
        break;
    case 1728:
        q.w = w1728;
        q.Pts = QuadPoints1728;
        break;
    default:
        *n = 1;
        q.w = w1;
        q.Pts = QuadPoints1;
        break;
    }
    return q;
}

IntSetting GetIntegrationSettings(double R, double (*plan)[4], int rows) {
    IntSetting s = {1, 1, 0, {w1, QuadPoints1}, {w1, QuadPoints1}, true};
    for (int i = 0; i < rows; ++i) {
        if (R < plan[i][0]) {
            s.OrderObs = (unsigned int)plan[i][1];
            s.OrderSrc = (unsigned int)plan[i][2];
            s.NumTerms = (unsigned int)plan[i][3];
            s.Default = false;
            break;
        }
    }
    /* A centroid-self pair must never execute the singular far-field
     * shortcut, even with an empty plan or an explicitly unsplit row. */
    if (R == 0.0) {
        if (s.OrderObs < 7)
            s.OrderObs = 7;
        if (s.OrderSrc < 7)
            s.OrderSrc = 7;
        if (s.NumTerms < 2)
            s.NumTerms = 2;
        s.Default = false;
    }
    if (s.OrderObs > 21 || s.OrderSrc > 21)
        pthread_once(&RulesReady, InitRules);
    s.RuleObs = SelectRule(&s.OrderObs);
    s.RuleSrc = SelectRule(&s.OrderSrc);
    return s;
}

static long double DotL(const double a[3], const double b[3]) {
    return (long double)a[0] * b[0] + (long double)a[1] * b[1] + (long double)a[2] * b[2];
}

static long double ZeroProduct(long double x, long double y) {
    return x == 0.0L ? 0.0L : x * y;
}

void ComputeSingularTerms(const double q1[], const double q2[], const double q3[],
                          const double normal[], const double rp[], const double q[], double K1n[],
                          double K2n[][3], double K4n[][3], unsigned int L) {
    /* Surface-divergence recurrences, n=2l-1:
     * J_l(e)=int_e R^n dl, B_l=sum_e m_e J_l(e), d_e=(a_e-rho).m_e.
     * K1_n=(sum d_e J_l+n h^2 K1_(n-2))/(n+2), n>=1;
     * K2_n=B_(l+1)/(n+2)+(rho-q)K1_n;
     * K3_n=n h normal K1_(n-2)-B_l; K4_n=K3_n x (rp-q).
     * The n=-1 base uses the solid angle. All edge moment storage has
     * L+2 rows: K2 at l=L genuinely needs J_(L+1).
     */
    if (L > MOM_MAX_SINGULAR_TERMS) {
        K1n[0] = NAN;
        for (int d = 0; d < 3; ++d)
            K2n[0][d] = K4n[0][d] = NAN;
        return;
    }
    double n[3], e1[3], e2[3], cross[3];
    const double normalLength = norm(normal);
    for (int d = 0; d < 3; ++d) {
        e1[d] = q2[d] - q1[d];
        e2[d] = q3[d] - q1[d];
    }
    crossProduct(e1, e2, cross);
    const double area2 = norm(cross);
    if (!(area2 > 0 && normalLength > 0) || !isfinite(area2) || !isfinite(normalLength)) {
        for (unsigned int l = 0; l <= L; ++l) {
            K1n[l] = NAN;
            for (int d = 0; d < 3; ++d)
                K2n[l][d] = K4n[l][d] = NAN;
        }
        return;
    }
    for (int d = 0; d < 3; ++d)
        n[d] = normal[d] / normalLength;
    const double orientation = DotL(cross, n) >= 0 ? 1.0 : -1.0;
    const double *vertex[3] = {q1, q2, q3};
    double delta[3], rminusq[3];
    for (int d = 0; d < 3; ++d) {
        delta[d] = rp[d] - q1[d];
        rminusq[d] = rp[d] - q[d];
    }
    long double h = DotL(delta, n);
    const long double scale = fmax(norm(e1), norm(e2));
    const long double geomEps = 32.0L * DBL_EPSILON * scale;
    /* Resolve a point represented on the plane as the symmetric trace.
     * The tolerance scales with mesh units. */
    if (fabsl(h) <= geomEps)
        h = 0;
    long double J[MOM_MAX_SINGULAR_TERMS + 2][3];
    long double B[MOM_MAX_SINGULAR_TERMS + 2][3] = {{0}};
    long double distance[3], K1[MOM_MAX_SINGULAR_TERMS + 1];
    for (int edge = 0; edge < 3; ++edge) {
        const double *a = vertex[edge], *b = vertex[(edge + 1) % 3];
        double e[3], m[3], da[3];
        for (int d = 0; d < 3; ++d) {
            e[d] = b[d] - a[d];
            da[d] = a[d] - rp[d];
        }
        const double length = norm(e);
        for (int d = 0; d < 3; ++d)
            e[d] /= length;
        crossProduct(e, n, m);
        for (int d = 0; d < 3; ++d)
            m[d] *= orientation;
        const long double sm = DotL(da, e), sp = sm + length;
        long double de = DotL(da, m);
        if (fabsl(de) <= geomEps)
            de = 0;
        distance[edge] = de;
        const long double a2 = de * de + h * h, aa = sqrtl(a2);
        const long double Rm = hypotl(sm, aa), Rp = hypotl(sp, aa);
        if (aa > 0)
            J[0][edge] = asinhl(sp / aa) - asinhl(sm / aa);
        else if (sm > 0)
            J[0][edge] = log1pl((long double)length / sm);
        else if (sp < 0)
            J[0][edge] = log1pl(-(long double)length / sp);
        else
            J[0][edge] = INFINITY; /* Point on this closed edge. */
        long double pm = Rm, pp = Rp;
        for (unsigned int l = 1; l <= L + 1; ++l) {
            J[l][edge] =
                (sp * pp - sm * pm + (2 * l - 1) * ZeroProduct(a2, J[l - 1][edge])) / (2 * l);
            pm *= Rm * Rm;
            pp *= Rp * Rp;
        }
        for (unsigned int l = 0; l <= L + 1; ++l)
            for (int d = 0; d < 3; ++d)
                B[l][d] += ZeroProduct(m[d], J[l][edge]);
    }
    long double signedOmega = 0;
    if (h != 0) {
        /* Stable solid-angle formula; sign is determined by h because
         * the moment is independent of the supplied vertex winding. */
        double v[3][3];
        long double len[3];
        for (int j = 0; j < 3; ++j) {
            for (int d = 0; d < 3; ++d)
                v[j][d] = vertex[j][d] - rp[d];
            len[j] = sqrtl(DotL(v[j], v[j]));
        }
        const long double den = len[0] * len[1] * len[2] + DotL(v[0], v[1]) * len[2] +
                                DotL(v[1], v[2]) * len[0] + DotL(v[2], v[0]) * len[1];
        const long double omega = 2 * atan2l(fabsl(h) * (long double)area2, den);
        signedOmega = copysignl(omega, h);
    }
    for (unsigned int l = 0; l <= L; ++l) {
        long double boundary = 0;
        for (int j = 0; j < 3; ++j)
            boundary += ZeroProduct(distance[j], J[l][j]);
        if (l == 0)
            K1[l] = boundary - h * signedOmega;
        else
            K1[l] = (boundary + (2 * l - 1) * h * h * K1[l - 1]) / (2 * l + 1);
        K1n[l] = (double)K1[l];
        long double K3[3];
        for (int d = 0; d < 3; ++d) {
            const long double normalTerm =
                l == 0 ? -n[d] * signedOmega : (2 * l - 1) * h * n[d] * K1[l - 1];
            K3[d] = normalTerm - B[l][d];
            K2n[l][d] =
                (double)(B[l + 1][d] / (2 * l + 1) + ((long double)rminusq[d] - h * n[d]) * K1[l]);
        }
        K4n[l][0] = (double)(ZeroProduct(rminusq[2], K3[1]) - ZeroProduct(rminusq[1], K3[2]));
        K4n[l][1] = (double)(ZeroProduct(rminusq[0], K3[2]) - ZeroProduct(rminusq[2], K3[0]));
        K4n[l][2] = (double)(ZeroProduct(rminusq[1], K3[0]) - ZeroProduct(rminusq[0], K3[1]));
    }
}

// One pair of triangular supports. Combine the four sign cases of
// OpenMoM fm_EJ_fn here so all cases use the same singularity extraction.
// The radiation term sin(kR)/R is regular, including at R = 0.
// Keep its quadrature identical across all separations. Mixing rules at
// the near boundary can swamp the residual power of a weak array mode.
static double radiationTerm(const Support *test, const Support *source, double lm, double ln,
                            double k, double eta) {
    double sum = 0.0;
    for (int i = 0; i < 7; ++i) {
        for (int j = 0; j < 7; ++j) {
            double dot = 0.0, r2 = 0.0;
            for (int d = 0; d < 3; ++d) {
                double a = 0.0, b = 0.0;
                for (int v = 0; v < 3; ++v) {
                    a += QuadPoints7[i][v] * test->vertex[v][d];
                    b += QuadPoints7[j][v] * source->vertex[v][d];
                }
                r2 += (a - b) * (a - b);
                dot += (a - test->freeVertex[d]) * (b - source->freeVertex[d]);
            }
            double r = sqrt(r2);
            double kernel = r == 0.0 ? k : sin(k * r) / r;
            sum += w7[i] * w7[j] * (dot - 4.0 / (k * k)) * kernel;
        }
    }
    return -k * eta * lm * ln * sum / (16.0 * M_PI);
}

static double complex integrate(const Support *test, const Support *source, double lm, double ln,
                                double k, double eta, int reciprocal) {
    const double *q1m = test->vertex[0], *q2m = test->vertex[1], *q3m = test->vertex[2];
    const double *q1n = source->vertex[0], *q2n = source->vertex[1], *q3n = source->vertex[2];
    const double *p = test->freeVertex, *q = source->freeVertex;
    double rp[3], rq[3], Temp[3], edge1[3], edge2[3], Normal[3];
    double complex MatEl = 0, G, Gtemp1, Gtemp2;
    const double k_sq = k * k;
    for (int d = 0; d < 3; ++d) {
        Temp[d] = test->centre[d] - source->centre[d];
        edge1[d] = q2n[d] - q1n[d];
        edge2[d] = q3n[d] - q1n[d];
    }
    double R = norm(Temp);
    const double wavelength = 2 * M_PI / k;
    // Keep potentially touching supports in the singular branch, even on coarse meshes.
    const double nearLimit = fmax(0.032 * wavelength, 1.001 * (test->radius + source->radius));
    double plan[][4] = {{nearLimit, 256, 7, 3}, {0.30 * wavelength, 7, 7, 0}, {INFINITY, reciprocal ? 7 : 3, reciprocal ? 7 : 3, 0}};
    IntSetting Settings = GetIntegrationSettings(R, plan, 3);
    double K1n[4], K2n[4][3], K4n[4][3];
    crossProduct(edge1, edge2, Normal);
    double Area = 0.5 * norm(Normal);
    for (int d = 0; d < 3; ++d)
        Normal[d] /= 2 * Area;

    for (unsigned int j = 0; j < Settings.OrderObs; j++) {
        rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                Settings.RuleObs.Pts[j][2] * q3m[0];
        rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                Settings.RuleObs.Pts[j][2] * q3m[1];
        rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                Settings.RuleObs.Pts[j][2] * q3m[2];

        if (Settings.NumTerms > 0) {
            ComputeSingularTerms(q1n, q2n, q3n, Normal, rp, q, K1n, K2n, K4n, Settings.NumTerms);
        }

        Gtemp2 = 0.0 + 0.0 * I;
        complex double Factor = 1.0 + 0.0 * I;
        for (int l = 0; l < (int)(Settings.NumTerms); l++) {
            if (l > 0) {
                Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
            }
            Gtemp2 += Factor * ((rp[0] - p[0]) * K2n[l][0] + (rp[1] - p[1]) * K2n[l][1] +
                                (rp[2] - p[2]) * K2n[l][2] - 4.0 * K1n[l] / k_sq);
        }

        for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
            rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                    Settings.RuleSrc.Pts[i][2] * q3n[0];
            rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                    Settings.RuleSrc.Pts[i][2] * q3n[1];
            rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                    Settings.RuleSrc.Pts[i][2] * q3n[2];

            Temp[0] = rp[0] - rq[0];
            Temp[1] = rp[1] - rq[1];
            Temp[2] = rp[2] - rq[2];

            R = norm(Temp);

            G = G_dynamic(k, R, Settings.NumTerms);

            Gtemp1 = (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                       (rp[2] - p[2]) * (rq[2] - q[2])) -
                      4.0 / k_sq) *
                     G;

            MatEl += -0.25 * Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * I * k * eta * lm * ln *
                     (Gtemp1 + Gtemp2 / (4.0 * M_PI * Area));
        }
    }
    // The singularity extraction uses different rules on test and source.
    // Average the two ordered reactions before projection. For nonsingular
    // pairs the identical rules already give transpose symmetry to roundoff.
    if (reciprocal && Settings.NumTerms) {
        double complex reverse = integrate(source, test, ln, lm, k, eta, 0);
        return radiationTerm(test, source, lm, ln, k, eta) +
               I * (0.5 * (cimag(MatEl) + cimag(reverse)));
    }
    return MatEl;
}

Reaction openMomEFIE(const Support test[2], const Support source[2], double lm, double ln, double k,
                     double eta, int ground, int reciprocal) {
    double complex value = 0;
    for (int n = 0; n < 2; ++n) {
        if (ground && source[n].centre[2] < 0)
            continue;
        Support image;
        if (ground) {
            // Reflect the vertices first. integrate() forms the new oriented normal.
            image = source[n];
            image.centre[2] *= -1;
            image.freeVertex[2] *= -1;
            for (int j = 0; j < 3; ++j)
                image.vertex[j][2] *= -1;
        }
        for (int m = 0; m < 2; ++m) {
            if (ground && test[m].centre[2] < 0)
                continue;
            double complex term = integrate(&test[m], &source[n], lm, ln, k, eta, reciprocal);
            if (ground)
                term -= integrate(&test[m], &image, lm, ln, k, eta, reciprocal);
            value += m == n ? term : -term;
        }
    }
    return (Reaction){creal(value), cimag(value)};
}
