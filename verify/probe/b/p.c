#include <stddef.h>
#include <stdint.h>
double probe_sum(const double *x, size_t n) { double s = 0; for (size_t i = 0; i < n; i++) s += x[i]; return s; }
int32_t probe_fill(double *x, size_t n, int64_t *len) { for (size_t i = 0; i < n; i++) x[i] = (double) i; *len = (int64_t) n; return 0; }
