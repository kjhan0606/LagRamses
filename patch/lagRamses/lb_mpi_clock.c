/* Intel MPI / mpif.h passes handles and choice buffers by address. The
 * executable's --wrap bindings forward those addresses unchanged. Exclude
 * blocking calls from the spatial load sample, even when MPI busy-spins.
 * Nonblocking posts stay in the sample: only completion blocks the caller.
 * MPI is funneled through the RAMSES control thread. */
#include <time.h>
extern volatile int lb_clock_on;
extern volatile double lb_mpi_seconds;

static double seconds(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1.e-9 * t.tv_nsec;
}

#define ARGS2 void *a, void *b
#define ARGS3 ARGS2, void *c
#define ARGS4 ARGS3, void *d
#define ARGS5 ARGS4, void *e
#define ARGS6 ARGS5, void *f
#define ARGS7 ARGS6, void *g
#define ARGS8 ARGS7, void *h
#define ARGS9 ARGS8, void *i
#define ARGS10 ARGS9, void *j
#define WRAP(name,n,...)                                              \
    extern void __real_mpi_##name##_(ARGS##n);                        \
    void __wrap_mpi_##name##_(ARGS##n) {                              \
        const int active = lb_clock_on;                               \
        const double start = active ? seconds() : 0.;                 \
        __real_mpi_##name##_(__VA_ARGS__);                            \
        if (active) lb_mpi_seconds += seconds() - start;              \
    }

WRAP(barrier,2,a,b)
WRAP(wait,3,a,b,c)
WRAP(waitall,4,a,b,c,d)
WRAP(bcast,6,a,b,c,d,e,f)
WRAP(send,7,a,b,c,d,e,f,g)
WRAP(recv,8,a,b,c,d,e,f,g,h)
WRAP(allreduce,7,a,b,c,d,e,f,g)
WRAP(reduce,8,a,b,c,d,e,f,g,h)
WRAP(allgather,8,a,b,c,d,e,f,g,h)
WRAP(allgatherv,9,a,b,c,d,e,f,g,h,i)
WRAP(gather,9,a,b,c,d,e,f,g,h,i)
WRAP(scatter,9,a,b,c,d,e,f,g,h,i)
WRAP(alltoall,8,a,b,c,d,e,f,g,h)
WRAP(alltoallv,10,a,b,c,d,e,f,g,h,i,j)
