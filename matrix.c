#include "matrix.h"

/* 2x2、row-major：|a00 a01; a10 a11| = a00*a11 - a01*a10 */
void MatrixDet2x2(float* matrixA, float* result)
{
    *result = matrixA[0] * matrixA[3] - matrixA[1] * matrixA[2];
}
