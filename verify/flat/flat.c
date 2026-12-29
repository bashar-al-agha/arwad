/* The part of the flat interface that all engines share: see flat.h. */
#include "flat.h"
#include <limits.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef struct { void (*run)(void *); void *arg; } job;

static pthread_mutex_t one = PTHREAD_MUTEX_INITIALIZER;  /* one call at a time */
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t changed = PTHREAD_COND_INITIALIZER;
static job *todo = NULL;
static pid_t started = 0;

static void *work(void *unused)
{
    (void) unused;
    pthread_mutex_lock(&lock);
    for (;;) {
        while (todo == NULL) pthread_cond_wait(&changed, &lock);
        job *j = todo;
        pthread_mutex_unlock(&lock);
        j->run(j->arg);
        pthread_mutex_lock(&lock);
        todo = NULL;
        pthread_cond_broadcast(&changed);
    }
    return NULL;
}

void arwad_flat_run(void (*run)(void *), void *arg)
{
    job j = {run, arg};
    pthread_mutex_lock(&one);
    pthread_mutex_lock(&lock);
    if (started != getpid()) {
        pthread_attr_t attr;
        pthread_t thread;
        pthread_attr_init(&attr);
        pthread_attr_setstacksize(&attr, (size_t) 64 << 20);
        pthread_attr_setdetachstate(&attr, PTHREAD_CREATE_DETACHED);
        if (pthread_create(&thread, &attr, work, NULL) != 0) abort();
        pthread_attr_destroy(&attr);
        started = getpid();
    }
    todo = &j;
    pthread_cond_broadcast(&changed);
    while (todo != NULL) pthread_cond_wait(&changed, &lock);
    pthread_mutex_unlock(&lock);
    pthread_mutex_unlock(&one);
}

double arwad_flat_na(void)
{
    uint64_t bits = 0x7FF00000000007A2u;
    double x;
    memcpy(&x, &bits, sizeof x);
    return x;
}

int32_t arwad_flat_take(int32_t st, int type, void *buf, int64_t len, double *out, size_t cap)
{
    if (type < 0) st = -2;
    if (st == 0 || st == 1) {
        st = 0;
        if (type >= 1 && type <= 3) {
            if ((uint64_t) len > cap) {
                st = -1;
            } else if (type == 1) {
                if (len > 0) memcpy(out, buf, (size_t) len * sizeof(double));
            } else {
                const int32_t *v = buf;
                for (int64_t i = 0; i < len; i++) out[i] = v[i] == INT_MIN ? arwad_flat_na() : (double) v[i];
            }
        }
    }
    free(buf);
    return st;
}
