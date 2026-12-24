#include "matrix.h"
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