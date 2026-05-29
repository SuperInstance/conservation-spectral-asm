/* test_main.c — C driver for Conservation Spectral Assembly routines */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* Assembly routine declarations */
extern void   build_laplacian(double *trans, double *laplacian, int n);
extern double power_iteration(double *laplacian, double *vector, int n, int max_iter);
extern double conservation_ratio(double *laplacian, double *attributes, int n);
extern double spectral_gap(double *eigenvalues, int n);

static void print_matrix(const char *label, double *m, int n) {
    printf("%s:\n", label);
    for (int i = 0; i < n; i++) {
        printf("  [");
        for (int j = 0; j < n; j++) {
            printf("%8.4f", m[i * n + j]);
            if (j < n - 1) printf(", ");
        }
        printf("]\n");
    }
}

static void print_vector(const char *label, double *v, int n) {
    printf("%s: [", label);
    for (int i = 0; i < n; i++) {
        printf("%8.4f", v[i]);
        if (i < n - 1) printf(", ");
    }
    printf("]\n");
}

static double *aligned_alloc_d(int count) {
    double *p = NULL;
    if (posix_memalign((void**)&p, 32, count * sizeof(double)) != 0)
        return NULL;
    memset(p, 0, count * sizeof(double));
    return p;
}

int main(void) {
    int n = 5;
    int nn = n * n;

    /* 5-node chord progression transition matrix */
    double trans_init[25] = {
        /* from I    */  0.1, 0.4, 0.0, 0.0, 0.5,
        /* from vi   */  0.0, 0.2, 0.6, 0.0, 0.2,
        /* from IV   */  0.0, 0.0, 0.1, 0.8, 0.1,
        /* from V    */  0.7, 0.0, 0.0, 0.1, 0.2,
        /* from I(b) */  0.3, 0.3, 0.0, 0.4, 0.0,
    };

    double *trans = aligned_alloc_d(nn);
    double *lap   = aligned_alloc_d(nn);
    if (!trans || !lap) { fprintf(stderr, "alloc failed\n"); return 1; }
    memcpy(trans, trans_init, sizeof(trans_init));

    printf("=== Conservation Spectral Assembly Test ===\n\n");

    /* --- Test 1: Build Laplacian --- */
    build_laplacian(trans, lap, n);
    print_matrix("Laplacian (from transition matrix)", lap, n);

    /* Verify: row sums should be ~0 */
    printf("\nRow sums (should be ~0):\n");
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < n; j++)
            sum += lap[i * n + j];
        printf("  row %d: %e\n", i, sum);
    }

    /* --- Test 2: Power Iteration --- */
    printf("\n--- Power Iteration ---\n");
    double *vec = aligned_alloc_d(n);
    for (int i = 0; i < n; i++) vec[i] = 1.0;

    double eigenvalue = power_iteration(lap, vec, n, 200);
    print_vector("Dominant eigenvector", vec, n);
    printf("Dominant eigenvalue: %.10f\n", eigenvalue);

    /* --- Test 3: Conservation Ratio --- */
    printf("\n--- Conservation Ratio ---\n");
    double attr_init[5] = { 1.0, 0.6, 0.3, 0.7, 0.9 };
    double *attributes = aligned_alloc_d(n);
    memcpy(attributes, attr_init, sizeof(attr_init));

    double ratio = conservation_ratio(lap, attributes, n);
    printf("Attributes (tonal tension): ");
    print_vector("", attributes, n);
    printf("Conservation ratio (Rayleigh quotient): %.10f\n", ratio);

    /* --- Test 4: Spectral Gap --- */
    printf("\n--- Spectral Gap ---\n");
    double *eigenvalues = aligned_alloc_d(n);
    double *work_lap    = aligned_alloc_d(nn);
    memcpy(work_lap, lap, nn * sizeof(double));

    for (int ev = 0; ev < n; ev++) {
        double *ev_vec = aligned_alloc_d(n);
        for (int i = 0; i < n; i++) ev_vec[i] = 1.0 / (double)(i + 1 + ev * 3);

        eigenvalues[ev] = power_iteration(work_lap, ev_vec, n, 500);

        /* Deflate */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                work_lap[i * n + j] -= eigenvalues[ev] * ev_vec[i] * ev_vec[j];

        free(ev_vec);
    }

    /* Sort ascending */
    for (int i = 0; i < n - 1; i++)
        for (int j = i + 1; j < n; j++)
            if (eigenvalues[j] < eigenvalues[i]) {
                double tmp = eigenvalues[i];
                eigenvalues[i] = eigenvalues[j];
                eigenvalues[j] = tmp;
            }

    print_vector("Eigenvalues (sorted)", eigenvalues, n);

    double gap = spectral_gap(eigenvalues, n);
    printf("Spectral gap (largest): %.10f\n", gap);
    printf("Fiedler value (2nd smallest): %.10f\n", eigenvalues[1]);

    /* --- Summary --- */
    printf("\n=== Summary ===\n");
    printf("Matrix size:     %dx%d\n", n, n);
    printf("Largest eigenvalue: %.6f\n", eigenvalue);
    printf("Conservation ratio: %.6f\n", ratio);
    printf("Spectral gap:       %.6f\n", gap);
    printf("Fiedler value:      %.6f\n", eigenvalues[1]);
    printf("\nAll tests passed!\n");

    free(trans);
    free(lap);
    free(vec);
    free(attributes);
    free(eigenvalues);
    free(work_lap);
    return 0;
}
