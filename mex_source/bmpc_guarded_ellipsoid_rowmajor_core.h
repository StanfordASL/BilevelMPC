#ifndef BMPC_GUARDED_ELLIPSOID_ROWMAJOR_CORE_H
#define BMPC_GUARDED_ELLIPSOID_ROWMAJOR_CORE_H
#include <stddef.h>

typedef struct {
    const double *Aregion; /* nr x ny, MATLAB column-major */
    const double *bregion; /* nr */
    const double *Qvalue;  /* ny x ny, MATLAB column-major */
    const double *pvalue;  /* ny */
    double cvalue;
    size_t nr;
} bmpc_piece;

typedef struct {
    size_t n, m, ny, np;
    const double *A;       /* m x n */
    const double *pairIndex; /* m; 0=direct, otherwise 1-based earlier opposite row */
    const double *rhs;     /* m */
    const double *rowNorm; /* m, as computed in MATLAB */
    const double *F;       /* ny x n */
    const double *y0;      /* ny */
    const double *P0;      /* ny x ny */
    const bmpc_piece *pieces;
    const double *xi0;     /* n */
    const double *Q0;      /* n x n initial SPD ellipsoid, MATLAB column major */
    int deepCut;
    double cap, capTol, linTol, mapTol;
    size_t maxIter;
    int saveHistory;
} bmpc_problem;

enum {
    BMPC_CERTIFICATE_CANDIDATE=1,
    BMPC_MAX_ITER=2,
    BMPC_UNCOVERED=3,
    BMPC_DEGENERATE=4,
    BMPC_INVALID_INPUT=5,
    BMPC_EMPTY_CUT=6
};

typedef struct {
    int code;
    size_t iterations, upperCuts, valueCuts, baseCuts, uncoveredQueries, oracleCalls;
    size_t piece; /* MATLAB 1-based; zero if none */
    double value;
    double maxDepth, meanDepth;
    size_t deepCuts;
} bmpc_result;

/* center: n, history: optional (maxIter x 7 column-major); uses heap work buffers */
int bmpc_solve_ellipsoid_rowmajor(const bmpc_problem *p, double *center,
                         double *history, bmpc_result *out);
#endif
