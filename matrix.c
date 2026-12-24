#include "matrix.h"

#ifndef MATRIX_SIZE
#define MATRIX_SIZE 3
#endif

void MatrixTranspose(float* matrixA, float* result)
{
    int row, col;

    for (row = 0; row < MATRIX_SIZE; ++row)
    {
        for (col = 0; col < MATRIX_SIZE; ++col)
        {
            result[col * MATRIX_SIZE + row] = matrixA[row * MATRIX_SIZE + col];
        }
    }
}
