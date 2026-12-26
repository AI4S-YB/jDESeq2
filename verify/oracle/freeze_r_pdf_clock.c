/* Verification only: R 4.1.2 devPS.c:PDF_startfile calls time(NULL).
 * Pin that clock in the oracle process, not in Java or the host. This does
 * not rewrite PDF bytes or replace R's formatter/compressor.
 */
#include <time.h>

#ifndef PDF_TEST_EPOCH
#error Define PDF_TEST_EPOCH to the Unix seconds of the reference run
#endif

time_t time(time_t *out)
{
    const time_t epoch = (time_t) PDF_TEST_EPOCH;
    if (out) *out = epoch;
    return epoch;
}
