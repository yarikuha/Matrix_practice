#include <math.h>
#include "matrix.h"

void MatrixPseudoInverse3x3(float* matrixA, float* result) {
    double A[3][3];
    double S[3][3]; // A^T * A (3x3 對稱矩陣)
    double V[3][3]; // 特徵向量矩陣（欄向量）

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            A[i][j] = (double)matrixA[i * 3 + j];
            V[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }

    // 計算 S = A^T * A
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            double sum = 0.0;
            for (int k = 0; k < 3; k++) {
                sum += A[k][i] * A[k][j];
            }
            S[i][j] = sum;
        }
    }

    // Jacobi 特徵分解對角化 S
    for (int iter = 0; iter < 50; iter++) {
        int p = 0, q = 1;
        double max_off = fabs(S[0][1]);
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

        double diag_scale = fabs(S[0][0]) + fabs(S[1][1]) + fabs(S[2][2]);
        if (diag_scale == 0.0 || max_off <= 1e-15 * diag_scale) {
            break;
        }

        double app = S[p][p];
        double aqq = S[q][q];
        double apq = S[p][q];

        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0)
            ? 1.0 / (tau + sqrt(1.0 + tau * tau))
            : -1.0 / (-tau + sqrt(1.0 + tau * tau));
        double c = 1.0 / sqrt(1.0 + t * t);
        double s = t * c;

        S[p][p] = app - t * apq;
        S[q][q] = aqq + t * apq;
        S[p][q] = 0.0;
        S[q][p] = 0.0;

        for (int k = 0; k < 3; k++) {
            if (k != p && k != q) {
                double skp = S[k][p];
                double skq = S[k][q];
                S[k][p] = S[p][k] = c * skp - s * skq;
                S[k][q] = S[q][k] = s * skp + c * skq;
            }
        }

        for (int k = 0; k < 3; k++) {
            double vkp = V[k][p];
            double vkq = V[k][q];
            V[k][p] = c * vkp - s * vkq;
            V[k][q] = s * vkp + c * vkq;
        }
    }

    // 找出最大特徵值，用來設定奇異值過濾門檻
    double max_lambda = 0.0;
    for (int i = 0; i < 3; i++) {
        if (S[i][i] > max_lambda) {
            max_lambda = S[i][i];
        }
    }

    double temp[9] = {0};
    if (max_lambda > 1e-30) {
        double tol = max_lambda * 1e-10;
        double pinvS[3][3] = {{0}};

        for (int k = 0; k < 3; k++) {
            double lambda = S[k][k];
            if (lambda > tol) {
                double inv_lambda = 1.0 / lambda;
                for (int i = 0; i < 3; i++) {
                    for (int j = 0; j < 3; j++) {
                        pinvS[i][j] += inv_lambda * V[i][k] * V[j][k];
                    }
                }
            }
        }

        // A+ = (A^T * A)+ * A^T
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                double sum = 0.0;
                for (int k = 0; k < 3; k++) {
                    sum += pinvS[i][k] * A[j][k];
                }
                temp[i * 3 + j] = sum;
            }
        }
    }

    for (int i = 0; i < 9; i++) {
        result[i] = (float)temp[i];
    }
}