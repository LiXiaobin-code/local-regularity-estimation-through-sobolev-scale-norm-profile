#include "mex.h"
#include <cmath>

namespace {

const double* getVector(const mxArray* a, mwSize& n, const char* name) {
    if (!mxIsDouble(a) || mxIsComplex(a)) {
        mexErrMsgIdAndTxt("helper1d_eno5_mex:TypeError", "%s must be a real double array.", name);
    }
    n = mxGetNumberOfElements(a);
    return mxGetPr(a);
}

double getScalar(const mxArray* a, const char* name) {
    if (!mxIsDouble(a) || mxIsComplex(a) || mxGetNumberOfElements(a) != 1) {
        mexErrMsgIdAndTxt("helper1d_eno5_mex:TypeError", "%s must be a real double scalar.", name);
    }
    return mxGetScalar(a);
}

} // namespace

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if (nrhs != 9) {
        mexErrMsgIdAndTxt("helper1d_eno5_mex:InputError",
            "Expected 9 inputs: f_m2,f_m1,f_0,f_p1,f_p2,f_p3,xi,dx,y.");
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("helper1d_eno5_mex:OutputError", "Expected one output.");
    }

    mwSize n1, n2, n3, n4, n5, n6, nxi, ny;
    const double* f1 = getVector(prhs[0], n1, "f_m2");
    const double* f2 = getVector(prhs[1], n2, "f_m1");
    const double* f3 = getVector(prhs[2], n3, "f_0");
    const double* f4 = getVector(prhs[3], n4, "f_p1");
    const double* f5 = getVector(prhs[4], n5, "f_p2");
    const double* f6 = getVector(prhs[5], n6, "f_p3");
    const double* xi = getVector(prhs[6], nxi, "xi");
    const double dx = getScalar(prhs[7], "dx");
    const double* y = getVector(prhs[8], ny, "y");

    const mwSize n = n1;
    if (n2 != n || n3 != n || n4 != n || n5 != n || n6 != n || nxi != n || ny != n) {
        mexErrMsgIdAndTxt("helper1d_eno5_mex:SizeError", "All vector inputs must have the same number of elements.");
    }

    plhs[0] = mxCreateDoubleMatrix(n, 1, mxREAL);
    double* out = mxGetPr(plhs[0]);

    // The MATLAB helper expands from the central pair until all six
    // candidate nodes are included. For this fixed ENO5 helper the final
    // left index is therefore always the first node, so the output is the
    // degree-5 Newton interpolant on X = [-2,-1,0,1,2,3].
    for (mwSize idx = 0; idx < n; ++idx) {
        const double t = (y[idx] - xi[idx]) / dx;

        const double d12 = f2[idx] - f1[idx];
        const double d22 = f3[idx] - f2[idx];
        const double d32 = f4[idx] - f3[idx];
        const double d42 = f5[idx] - f4[idx];
        const double d52 = f6[idx] - f5[idx];

        const double d13 = (d22 - d12) / 2.0;
        const double d23 = (d32 - d22) / 2.0;
        const double d33 = (d42 - d32) / 2.0;
        const double d43 = (d52 - d42) / 2.0;

        const double d14 = (d23 - d13) / 3.0;
        const double d24 = (d33 - d23) / 3.0;
        const double d34 = (d43 - d33) / 3.0;

        const double d15 = (d24 - d14) / 4.0;
        const double d25 = (d34 - d24) / 4.0;
        const double d16 = (d25 - d15) / 5.0;

        double val = f1[idx];
        double prod = 1.0;
        prod *= (t + 2.0);
        val += d12 * prod;
        prod *= (t + 1.0);
        val += d13 * prod;
        prod *= t;
        val += d14 * prod;
        prod *= (t - 1.0);
        val += d15 * prod;
        prod *= (t - 2.0);
        val += d16 * prod;
        out[idx] = val;
    }
}
