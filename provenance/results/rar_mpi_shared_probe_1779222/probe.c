#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
    int rank, size, sum = 0, nlen, local, expected, requested;
    char host[MPI_MAX_PROCESSOR_NAME];
    const char *tasks = getenv("SLURM_NTASKS");
    if (!tasks || (requested = atoi(tasks)) <= 0) return 4;
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS) return 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Get_processor_name(host, &nlen);
    local = rank + 1;
    if (MPI_Allreduce(&local, &sum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD) != MPI_SUCCESS)
        MPI_Abort(MPI_COMM_WORLD, 2);
    expected = size * (size + 1) / 2;
    if (sum != expected || size != requested) MPI_Abort(MPI_COMM_WORLD, 3);
    printf("rank=%d size=%d host=%s sum=%d\n", rank, size, host, sum);
    fflush(stdout);
    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Finalize();
    return 0;
}
