#include "matrix.h"
#include <math.h>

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

void MatrixAddition(float* matrixA, float* matrixB, float* result)
{
    int i;

    for (i = 0; i < MATRIX_SIZE * MATRIX_SIZE; ++i)
    {
        result[i] = matrixA[i] + matrixB[i];
    }
}

void MatrixElementWiseMultiplication(float* matrixA, float* matrixB, float* result)
{
    int i;

    for (i = 0; i < MATRIX_SIZE * MATRIX_SIZE; ++i)
    {
        result[i] = matrixA[i] * matrixB[i];
    }
}

void MatrixMultiplication(float* matrixA, float* matrixB, float* result) {
    float temp[9] = {0};

    for (int row = 0; row < 3; row++) {
        for (int col = 0; col < 3; col++) {
            float sum = 0.0f;
            for (int k = 0; k < 3; k++) {
                sum += matrixA[row * 3 + k] * matrixB[k * 3 + col];
            }
            temp[row * 3 + col] = sum;
        }
    }

    for (int i = 0; i < 9; i++) {
        result[i] = temp[i];
    }
}

/* 2x2、row-major：|a00 a01; a10 a11| = a00*a11 - a01*a10 */
void MatrixDet2x2(float* matrixA, float* result)
{
    *result = matrixA[0] * matrixA[3] - matrixA[1] * matrixA[2];
}

void MatrixDet3x3(float* matrixA, float* result)
{
    float a = matrixA[0];
    float b = matrixA[1];
    float c = matrixA[2];
    float d = matrixA[3];
    float e = matrixA[4];
    float f = matrixA[5];
    float g = matrixA[6];
    float h = matrixA[7];
    float i = matrixA[8];

    *result = a * (e * i - f * h)
            - b * (d * i - f * g)
            + c * (d * h - e * g);
}

void MatrixAdjoint3x3(float* matrixA, float* result)
{
    float a = matrixA[0];
    float b = matrixA[1];
    float c = matrixA[2];
    float d = matrixA[3];
    float e = matrixA[4];
    float f = matrixA[5];
    float g = matrixA[6];
    float h = matrixA[7];
    float i = matrixA[8];

    result[0] = e*i - f*h;
    result[1] = c*h - b*i;
    result[2] = b*f - c*e;

    result[3] = f*g - d*i;
    result[4] = a*i - c*g;
    result[5] = c*d - a*f;

    result[6] = d*h - e*g;
    result[7] = b*g - a*h;
    result[8] = a*e - b*d;
}

void MatrixInverse3x3(float* matrixA, float* result)
{
    float det;
    float adj[9];

    MatrixDet3x3(matrixA, &det);

    if (det == 0.0f)
    {
        for (int i = 0; i < 9; i++)
        {
            result[i] = NAN;
        }
        return;
    }

    MatrixAdjoint3x3(matrixA, adj);

    for (int i = 0; i < 9; i++)
    {
        result[i] = adj[i] / det;
    }
}
