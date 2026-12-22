/* consumer.c - the smallest complete program: solve 2x + y = 5, x - y = 1 and print x = 2, y = 1. */
#include <abspack.h>
#include <stdio.h>

int main(void) {
    const double A[] = {2, 1, 1, -1}; /* by columns */
    const double b[] = {5, 1};
    double x[2];
    int status = absp_dsolve(2, 2, 1, A, 2, b, 2, -1, -1, x, 2, NULL);
    if (status != ABSP_OK) {
        printf("%s\n", absp_last_error());
        return 1;
    }
    printf("abspack %d (%s): x = %g, y = %g\n", absp_version(), absp_blas(), x[0], x[1]);
    return 0;
}
