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
    int row, col, k, i;

    for (row = 0; row < 3; row++) {
        for (col = 0; col < 3; col++) {
            float sum = 0.0f;
            for (k = 0; k < 3; k++) {
                sum += matrixA[row * 3 + k] * matrixB[k * 3 + col];
            }
            temp[row * 3 + col] = sum;
        }
    }

    for (i = 0; i < 9; i++) {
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
    int i;

    MatrixDet3x3(matrixA, &det);

    if (det == 0.0f)
    {
        /* C89 沒有 NAN 巨集；此時 det 為 0，0/0 即得到 NaN */
        for (i = 0; i < 9; i++)
        {
            result[i] = det / det;
        }
        return;
    }

    MatrixAdjoint3x3(matrixA, adj);

    for (i = 0; i < 9; i++)
    {
        result[i] = adj[i] / det;
    }
}

void MatrixPseudoInverse3x3(float* matrixA, float* result) {
    double A[3][3];
    double S[3][3]; /* A^T * A (3x3 對稱矩陣) */
    double V[3][3]; /* 特徵向量矩陣（欄向量） */
    double temp[9] = {0};
    double max_lambda = 0.0;
    int i, j, k, iter;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            A[i][j] = (double)matrixA[i * 3 + j];
            V[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }

    /* 計算 S = A^T * A */
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            double sum = 0.0;
            for (k = 0; k < 3; k++) {
                sum += A[k][i] * A[k][j];
            }
            S[i][j] = sum;
        }
    }

    /* Jacobi 特徵分解對角化 S */
    for (iter = 0; iter < 50; iter++) {
        int p = 0, q = 1;
        double max_off = fabs(S[0][1]);
        double diag_scale, app, aqq, apq, tau, t, c, s;

        if (fabs(S[0][2]) > max_off) {
            p = 0;
            q = 2;
            max_off = fabs(S[0][2]);
        }
        if (fabs(S[1][2]) > max_off) {
            p = 1;
            q = 2;
            max_off = fabs(S[1][2]);
        }

        diag_scale = fabs(S[0][0]) + fabs(S[1][1]) + fabs(S[2][2]);
        if (diag_scale == 0.0 || max_off <= 1e-15 * diag_scale) {
            break;
        }

        app = S[p][p];
        aqq = S[q][q];
        apq = S[p][q];

        tau = (aqq - app) / (2.0 * apq);
        t = (tau >= 0.0)
            ? 1.0 / (tau + sqrt(1.0 + tau * tau))
            : -1.0 / (-tau + sqrt(1.0 + tau * tau));
        c = 1.0 / sqrt(1.0 + t * t);
        s = t * c;

        S[p][p] = app - t * apq;
        S[q][q] = aqq + t * apq;
        S[p][q] = 0.0;
        S[q][p] = 0.0;

        for (k = 0; k < 3; k++) {
            if (k != p && k != q) {
                double skp = S[k][p];
                double skq = S[k][q];
                S[k][p] = S[p][k] = c * skp - s * skq;
                S[k][q] = S[q][k] = s * skp + c * skq;
            }
        }

        for (k = 0; k < 3; k++) {
            double vkp = V[k][p];
            double vkq = V[k][q];
            V[k][p] = c * vkp - s * vkq;
            V[k][q] = s * vkp + c * vkq;
        }
    }

    /* 找出最大特徵值，用來設定奇異值過濾門檻 */
    for (i = 0; i < 3; i++) {
        if (S[i][i] > max_lambda) {
            max_lambda = S[i][i];
        }
    }

    if (max_lambda > 1e-30) {
        double tol = max_lambda * 1e-10;
        double pinvS[3][3] = {{0}};

        for (k = 0; k < 3; k++) {
            double lambda = S[k][k];
            if (lambda > tol) {
                double inv_lambda = 1.0 / lambda;
                for (i = 0; i < 3; i++) {
                    for (j = 0; j < 3; j++) {
                        pinvS[i][j] += inv_lambda * V[i][k] * V[j][k];
                    }
                }
            }
        }

        /* A+ = (A^T * A)+ * A^T */
        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                double sum = 0.0;
                for (k = 0; k < 3; k++) {
                    sum += pinvS[i][k] * A[j][k];
                }
                temp[i * 3 + j] = sum;
            }
        }
    }

    for (i = 0; i < 9; i++) {
        result[i] = (float)temp[i];
    }
}
