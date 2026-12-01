#ifndef CHRONO_H
#define CHRONO_H

#include <time.h>

/* Horloge monotone en secondes (mesure des phases, section 5.1). */
static inline double chrono(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

#endif
