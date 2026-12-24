#include "matrix.h"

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