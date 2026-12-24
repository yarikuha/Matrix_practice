#include "matrix.h"

#ifndef MATRIX_SIZE
#define MATRIX_SIZE 3
#endif

void MatrixElementWiseMultiplication(float* matrixA, float* matrixB, float* result)
{
    int i;

    for (i = 0; i < MATRIX_SIZE * MATRIX_SIZE; ++i)
    {
        result[i] = matrixA[i] * matrixB[i];
    }
}
