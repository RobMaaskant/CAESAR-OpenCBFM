// Dense, ordered PEC reactions in free space or above an infinite PEC plane. MATLAB owns the output buffer.
#include "mex.h"
#include "../buildmomblock/OpenMoM.h"
#include <algorithm>
#include <cmath>
#include <exception>
#include <future>
#include <thread>
#include <vector>

struct Basis {
    Support side[2];
    double length;
};

static double distance(const double *a, const double *b) {
    double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return std::sqrt(x * x + y * y + z * z);
}

// Each row holds the two ordered triangles, both free vertices and
// the edge length. Retain the native centroid and radius arithmetic.
static std::vector<Basis> unpack(const mxArray *input) {
    size_t n = mxGetM(input);
    const double *p = mxGetDoubles(input);
    std::vector<Basis> list(n);
    for (size_t i = 0; i < n; ++i) {
        Basis &b = list[i];
        b.length = p[i + 24 * n];
        for (int j = 0; j < 2; ++j) {
            Support &s = b.side[j];
            for (int d = 0; d < 3; ++d) {
                for (int v = 0; v < 3; ++v)
                    s.vertex[v][d] = p[i + n * (12 * j + 3 * v + d)];
                s.freeVertex[d] = p[i + n * (12 * j + 9 + d)];
                s.centre[d] = (s.vertex[0][d] + s.vertex[1][d] + s.vertex[2][d]) / 3;
            }
            s.radius = 0;
            for (int v = 0; v < 3; ++v)
                s.radius = (std::max)(s.radius, distance(s.vertex[v], s.centre));
        }
    }
    return list;
}

void mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) {
    if (nlhs != 1 || (nrhs < 4 || nrhs > 6))
        mexErrMsgIdAndTxt("OpenCBFM:args", "Expected Z = pecTile(test,source,k,eta[,ground[,reciprocal]]).");
    for (int j = 0; j < 4; ++j) {
        auto a = prhs[j];
        if (!mxIsDouble(a) || mxIsSparse(a) || mxIsComplex(a) || mxIsEmpty(a) ||
            mxGetNumberOfDimensions(a) != 2 ||
            (j < 2 ? mxGetN(a) != 25 : (mxGetNumberOfElements(a) != 1 || !(mxGetScalar(a) > 0))))
            mexErrMsgIdAndTxt("OpenCBFM:input", "Invalid PEC tile argument.");
        const double *v = mxGetDoubles(a);
        for (size_t i = 0; i < mxGetNumberOfElements(a); ++i)
            if (!std::isfinite(v[i]))
                mexErrMsgIdAndTxt("OpenCBFM:finite", "Nonfinite input.");
    }
    if (nrhs >= 5 && !mxIsLogicalScalar(prhs[4]))
        mexErrMsgIdAndTxt("OpenCBFM:ground", "Ground flag must be scalar logical.");
    if (nrhs == 6 && !mxIsLogicalScalar(prhs[5]))
        mexErrMsgIdAndTxt("OpenCBFM:reciprocal", "Reciprocal flag must be scalar logical.");
    const int reciprocal = nrhs == 6 && mxIsLogicalScalarTrue(prhs[5]);
    const int ground = nrhs >= 5 && mxIsLogicalScalarTrue(prhs[4]);
    size_t m = mxGetM(prhs[0]), n = mxGetM(prhs[1]);
    double k = mxGetScalar(prhs[2]), eta = mxGetScalar(prhs[3]);
    plhs[0] = mxCreateDoubleMatrix(m, n, mxCOMPLEX);
    auto z = mxGetComplexDoubles(plhs[0]);
    try {
        auto a = unpack(prhs[0]), b = unpack(prhs[1]);
        unsigned limit = (std::min)(8u, (std::max)(1u, std::thread::hardware_concurrency()));
        unsigned nt = (std::min)(size_t(limit), 1 + m * n / 2500);
        auto fill = [&](unsigned t) {
            for (size_t j = t; j < n; j += nt) {
                for (size_t i = 0; i < m; ++i) {
                    Reaction value =
                        openMomEFIE(a[i].side, b[j].side, a[i].length, b[j].length, k, eta, ground, reciprocal);
                    z[i + j * m].real = value.re;
                    z[i + j * m].imag = value.im;
                }
            }
        };
        std::vector<std::future<void>> tasks;
        for (unsigned t = 1; t < nt; ++t)
            tasks.push_back(std::async(std::launch::async, fill, t));
        fill(0);
        for (auto &task : tasks)
            task.get();
    } catch (const std::exception &e) {
        mexErrMsgIdAndTxt("OpenCBFM:assembly", "%s", e.what());
    }
}
