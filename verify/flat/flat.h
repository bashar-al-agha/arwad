/* A flat C interface to arwad's engines, for programs that are not R (docs/adr/0025-specification.md).
 * scripts/flat.R writes one function for each engine; this is the part they share. */
#ifndef ARWAD_FLAT_H
#define ARWAD_FLAT_H
#include <stddef.h>
#include <stdint.h>

/* Runs a function on the thread of the engines and waits for it. The runtime of Goose belongs
 * to the thread that started it; a caller may come from any thread, also with a small stack. */
void arwad_flat_run(void (*run)(void *), void *arg);

/* Copies a result into the caller's array, as doubles, and gives the status:
 *    0  a result
 *   -1  the array is too small (the caller learns the length)
 *   -2  no memory
 *  >1  the engine hands the case back to GNU R; the number is the reason */
int32_t arwad_flat_take(int32_t st, int type, void *buf, int64_t len, double *out, size_t cap);

/* R's missing value: the NaN whose low 32 bits are 1954. */
double arwad_flat_na(void);
#endif
