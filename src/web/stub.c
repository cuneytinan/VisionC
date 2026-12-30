/* WASI'de madvise yok; visionc.c onu yalnız büyük sayfa ipucu olarak çağırır. */
#include <stddef.h>
int madvise(void *p, size_t n, int k) { (void)p; (void)n; (void)k; return 0; }
