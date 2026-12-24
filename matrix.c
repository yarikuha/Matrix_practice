#include "matrix.h"

/* matrix.h 沒有傳入維度，先以 3x3、row-major 排列為準；
   如需其他正方形尺寸，可在編譯時定義 MATRIX_SIZE。 */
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
