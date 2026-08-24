#include "mex.h"
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

const double* requireDoubleVector(const mxArray* a, mwSize& n, const char* name) {
    if (!mxIsDouble(a) || mxIsComplex(a)) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:TypeError",
            "%s must be a real double array.", name);
    }
    n = mxGetNumberOfElements(a);
    return mxGetPr(a);
}

int requirePositiveIntegerScalar(const mxArray* a, const char* name) {
    if (!mxIsDouble(a) || mxIsComplex(a) || mxGetNumberOfElements(a) != 1) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:TypeError",
            "%s must be a real double scalar.", name);
    }
    const double v = mxGetScalar(a);
    const int iv = static_cast<int>(v);
    if (iv < 1 || std::abs(v - static_cast<double>(iv)) > 1e-9) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:ValueError",
            "%s must be a positive integer.", name);
    }
    return iv;
}

bool isCholFactor(const mxArray* factor) {
    if (!mxIsStruct(factor)) {
        return false;
    }
    const mxArray* method = mxGetField(factor, 0, "method");
    if (method == nullptr || !mxIsChar(method)) {
        return false;
    }
    char methodBuffer[16] = {0};
    mxGetString(method, methodBuffer, sizeof(methodBuffer));
    return std::string(methodBuffer) == "chol";
}

const double* getCholL(const mxArray* factor, mwSize neighborCount, int patternId) {
    if (!isCholFactor(factor)) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:FactorError",
            "Only chol factors are supported by this MEX function.");
    }
    const mxArray* L = mxGetField(factor, 0, "L");
    if (L == nullptr || !mxIsDouble(L) || mxIsComplex(L) ||
            mxGetM(L) != neighborCount || mxGetN(L) != neighborCount) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:FactorError",
            "Invalid Cholesky L for pattern %d.", patternId);
    }
    return mxGetPr(L);
}

} // namespace

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if (nrhs < 5 || nrhs > 6) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:InputError",
            "Expected values, neighborIndices, patternId, factors, nuId, and optional pointIds.");
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:OutputError", "Expected one output.");
    }

    mwSize numValues = 0;
    const double* values = requireDoubleVector(prhs[0], numValues, "values");

    if (!mxIsDouble(prhs[1]) || mxIsComplex(prhs[1])) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:TypeError",
            "neighborIndices must be a real double matrix.");
    }
    const double* neighborIndices = mxGetPr(prhs[1]);
    const mwSize numPoints = mxGetM(prhs[1]);
    const mwSize neighborCount = mxGetN(prhs[1]);

    mwSize patternLen = 0;
    const double* patternId = requireDoubleVector(prhs[2], patternLen, "patternId");
    if (numValues != numPoints || patternLen != numPoints) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:SizeError",
            "values, patternId, and neighborIndices row count must match.");
    }

    if (!mxIsCell(prhs[3])) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:TypeError",
            "factors must be a cell array.");
    }
    const mwSize numPatterns = mxGetM(prhs[3]);
    const mwSize numNu = mxGetN(prhs[3]);
    const int nuId = requirePositiveIntegerScalar(prhs[4], "nuId");
    if (static_cast<mwSize>(nuId) > numNu) {
        mexErrMsgIdAndTxt("native_norm_chol_batch_mex:ValueError",
            "nuId exceeds the number of factor columns.");
    }

    const double* pointIds = nullptr;
    mwSize numOut = numPoints;
    bool useSubset = false;
    if (nrhs == 6 && !mxIsEmpty(prhs[5])) {
        pointIds = requireDoubleVector(prhs[5], numOut, "pointIds");
        useSubset = true;
    }

    std::vector<const double*> LByPattern(numPatterns, nullptr);
    const mwIndex cellOffset = static_cast<mwIndex>((nuId - 1) * numPatterns);
    for (mwSize p = 0; p < numPatterns; ++p) {
        const mxArray* factor = mxGetCell(prhs[3], cellOffset + p);
        if (factor == nullptr) {
            mexErrMsgIdAndTxt("native_norm_chol_batch_mex:FactorError",
                "Missing factor for pattern %d.", static_cast<int>(p + 1));
        }
        LByPattern[p] = getCholL(factor, neighborCount, static_cast<int>(p + 1));
    }

    plhs[0] = mxCreateDoubleMatrix(numOut, 1, mxREAL);
    double* norms = mxGetPr(plhs[0]);

    #pragma omp parallel
    {
        std::vector<double> rhs(neighborCount, 0.0);
        std::vector<double> sol(neighborCount, 0.0);

        #pragma omp for schedule(static)
        for (mwIndex outId = 0; outId < static_cast<mwIndex>(numOut); ++outId) {
            mwIndex pointZeroBased;
            if (useSubset) {
                const double pointValue = pointIds[outId];
                pointZeroBased = static_cast<mwIndex>(pointValue - 1.0);
            } else {
                pointZeroBased = outId;
            }

            if (pointZeroBased >= numPoints) {
                norms[outId] = mxGetNaN();
                continue;
            }

            const int pId = static_cast<int>(patternId[pointZeroBased]);
            if (pId < 1 || static_cast<mwSize>(pId) > numPatterns) {
                norms[outId] = mxGetNaN();
                continue;
            }
            const double* L = LByPattern[static_cast<mwSize>(pId - 1)];

            for (mwSize j = 0; j < neighborCount; ++j) {
                const double neighborOneBased = neighborIndices[pointZeroBased + j * numPoints];
                const mwIndex neighborZeroBased = static_cast<mwIndex>(neighborOneBased - 1.0);
                rhs[j] = values[neighborZeroBased];
            }

            double norm2 = 0.0;
            for (mwSize row = 0; row < neighborCount; ++row) {
                double s = rhs[row];
                for (mwSize col = 0; col < row; ++col) {
                    s -= L[row + col * neighborCount] * sol[col];
                }
                const double diag = L[row + row * neighborCount];
                const double v = s / diag;
                sol[row] = v;
                norm2 += v * v;
            }

            if (!std::isfinite(norm2) || norm2 < -1e-10) {
                norms[outId] = mxGetNaN();
            } else {
                norms[outId] = std::sqrt(std::max(norm2, 0.0));
            }
        }
    }
}
