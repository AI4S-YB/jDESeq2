/* Reference-platform audit of the powl(10, kp) operands in R 4.1.2 format.c.
 * Run only on x86-64 glibc 2.35 with the default round-to-nearest mode.
 * The Java implementation constructs correctly rounded powers and applies
 * the one-ulp corrections recorded here, not a lookup of formatted outputs.
 */
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    if (LDBL_MANT_DIG != 64 || sizeof(long double) != 16) return 2;
    volatile long double base = 10.0L;
    static const long double table[] = {1e23, 1e24, 1e25, 1e26, 1e27};
    for (int k = 0; k < 5; ++k) {
        uint64_t sig;
        uint16_t exponent;
        memcpy(&sig, &table[k], 8);
        memcpy(&exponent, (const char *) &table[k] + 8, 2);
        fprintf(stderr, "TABLE %d %016llx %d\n", k + 23,
                (unsigned long long) sig, (int) exponent - 16383 - 63);
    }
    for (int k = -338; k <= 308; ++k) {
        long double value = powl(base, (long double) k);
        uint64_t sig;
        uint16_t exponent;
        memcpy(&sig, &value, 8);
        memcpy(&exponent, (const char *) &value + 8, 2);
        printf("%d %016llx %d\n", k, (unsigned long long) sig,
               (int) exponent - 16383 - 63);
    }
    return 0;
}
