/*
 * trans.c - Matrix transpose B = A^T
 *
 * Each transpose function must have a prototype of the form:
 * void trans(int M, int N, int A[N][M], int B[M][N]);
 *
 * A transpose function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_transpose(int M, int N, int A[N][M], int B[M][N]);

/*
 * transpose_submit - This is the solution transpose function that you
 *     will be graded on for Part B of the assignment. Do not change
 *     the description string "Transpose submission", as the driver
 *     searches for that string to identify the transpose function to
 *     be graded.
 */
char transpose_submit_desc[] = "Transpose submission";
void transpose_submit(int M, int N, int A[N][M], int B[M][N])
{
    int v0, v1, v2, v3, v4, v5, v6, v7;
    int i, j, k;

    if (M == 64 && N == 64) {
        /*
         * Process 8x8 blocks.  The upper-right 4x4 quadrant is staged in
         * the upper-right of B, then exchanged with the lower-left
         * quadrant while both parts are still in registers.
         */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (k = 0; k < 4; k++) {
                    v0 = A[i + k][j];
                    v1 = A[i + k][j + 1];
                    v2 = A[i + k][j + 2];
                    v3 = A[i + k][j + 3];
                    v4 = A[i + k][j + 4];
                    v5 = A[i + k][j + 5];
                    v6 = A[i + k][j + 6];
                    v7 = A[i + k][j + 7];

                    B[j][i + k] = v0;
                    B[j + 1][i + k] = v1;
                    B[j + 2][i + k] = v2;
                    B[j + 3][i + k] = v3;
                    B[j][i + k + 4] = v4;
                    B[j + 1][i + k + 4] = v5;
                    B[j + 2][i + k + 4] = v6;
                    B[j + 3][i + k + 4] = v7;
                }

                for (k = j + 4; k < j + 8; k++) {
                    v4 = A[i + 4][k - 4];
                    v5 = A[i + 5][k - 4];
                    v6 = A[i + 6][k - 4];
                    v7 = A[i + 7][k - 4];
                    v0 = B[k - 4][i + 4];
                    v1 = B[k - 4][i + 5];
                    v2 = B[k - 4][i + 6];
                    v3 = B[k - 4][i + 7];

                    B[k - 4][i + 4] = v4;
                    B[k - 4][i + 5] = v5;
                    B[k - 4][i + 6] = v6;
                    B[k - 4][i + 7] = v7;
                    B[k][i] = v0;
                    B[k][i + 1] = v1;
                    B[k][i + 2] = v2;
                    B[k][i + 3] = v3;
                    B[k][i + 4] = A[i + 4][k];
                    B[k][i + 5] = A[i + 5][k];
                    B[k][i + 6] = A[i + 6][k];
                    B[k][i + 7] = A[i + 7][k];
                }
            }
        }
    } else if (M == 32 && N == 32) {
        /*
         * A temporary row avoids repeatedly walking down B columns and
         * also prevents the diagonal A/B accesses from evicting each other.
         */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (k = 0; k < 8; k++) {
                    v0 = A[i + k][j];
                    v1 = A[i + k][j + 1];
                    v2 = A[i + k][j + 2];
                    v3 = A[i + k][j + 3];
                    v4 = A[i + k][j + 4];
                    v5 = A[i + k][j + 5];
                    v6 = A[i + k][j + 6];
                    v7 = A[i + k][j + 7];

                    B[j][i + k] = v0;
                    B[j + 1][i + k] = v1;
                    B[j + 2][i + k] = v2;
                    B[j + 3][i + k] = v3;
                    B[j + 4][i + k] = v4;
                    B[j + 5][i + k] = v5;
                    B[j + 6][i + k] = v6;
                    B[j + 7][i + k] = v7;
                }
            }
        }
    } else {
        /*
         * For non-square dimensions, cache one A-row block in registers
         * before walking down the corresponding B column.
         */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (k = 0; k < 8 && i + k < N; k++) {
                    v0 = v1 = v2 = v3 = 0;
                    v4 = v5 = v6 = v7 = 0;

                    if (j < M)
                        v0 = A[i + k][j];
                    if (j + 1 < M)
                        v1 = A[i + k][j + 1];
                    if (j + 2 < M)
                        v2 = A[i + k][j + 2];
                    if (j + 3 < M)
                        v3 = A[i + k][j + 3];
                    if (j + 4 < M)
                        v4 = A[i + k][j + 4];
                    if (j + 5 < M)
                        v5 = A[i + k][j + 5];
                    if (j + 6 < M)
                        v6 = A[i + k][j + 6];
                    if (j + 7 < M)
                        v7 = A[i + k][j + 7];

                    B[j][i + k] = v0;
                    if (j + 1 < M)
                        B[j + 1][i + k] = v1;
                    if (j + 2 < M)
                        B[j + 2][i + k] = v2;
                    if (j + 3 < M)
                        B[j + 3][i + k] = v3;
                    if (j + 4 < M)
                        B[j + 4][i + k] = v4;
                    if (j + 5 < M)
                        B[j + 5][i + k] = v5;
                    if (j + 6 < M)
                        B[j + 6][i + k] = v6;
                    if (j + 7 < M)
                        B[j + 7][i + k] = v7;
                }
            }
        }
    }
}

/*
 * trans - A simple baseline transpose function, not optimized for the cache.
 */
char trans_desc[] = "Simple row-wise scan transpose";
void trans(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; j++) {
            tmp = A[i][j];
            B[j][i] = tmp;
        }
    }
}

/*
 * registerFunctions - Register each transpose function with the driver.
 */
void registerFunctions()
{
    registerTransFunction(transpose_submit, transpose_submit_desc);
    registerTransFunction(trans, trans_desc);
}

/*
 * is_transpose - Check whether B is the transpose of A.
 */
int is_transpose(int M, int N, int A[N][M], int B[M][N])
{
    int i, j;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; ++j) {
            if (A[i][j] != B[j][i])
                return 0;
        }
    }
    return 1;
}
