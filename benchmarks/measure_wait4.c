#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <sys/wait.h>
#include <sys/resource.h>
#include <time.h>

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: measure_wait4 <out.meta> <cmd> [args...]\n"); return 2; }
    const char* meta = argv[1];
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    pid_t pid = fork();
    if (pid == 0) {
        execvp(argv[2], &argv[2]);
        perror("execvp");
        _exit(127);
    }
    int status = 0;
    struct rusage ru;
    wait4(pid, &status, 0, &ru);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    int rc = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
    double rss_mb = (double)ru.ru_maxrss / 1024.0;
    FILE* f = fopen(meta, "w");
    if (f) { fprintf(f, "{\"rc\":%d,\"wall_s\":%.2f,\"peak_rss_mb\":%.1f}\n", rc, dt, rss_mb); fclose(f); }
    return rc == 0 ? 0 : 1;
}
