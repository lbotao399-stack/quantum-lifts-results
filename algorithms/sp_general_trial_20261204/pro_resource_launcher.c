/* Bounded single-process scientific trial, Linux/x86-64.
 *
 * This launcher performs no mathematical calculation.  Its one child enters
 * an empty PID/network/IPC namespace and a read-only source/dependency root.
 * All generated files use one size-limited tmpfs.  Both processes have hard
 * AS/CPU limits; the child cannot fork, clone, alter limits/affinity, mount,
 * access a network, or create another namespace.  An in-process Python
 * bootstrap streams the final archive on fd 3.  Sampling is diagnostic;
 * the memory proof is the sum of hard AS limits, not a sampled maximum.
 */
#define _GNU_SOURCE
#include <assert.h>
#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <limits.h>
#include <linux/audit.h>
#include <linux/capability.h>
#include <linux/filter.h>
#include <linux/mount.h>
#include <linux/seccomp.h>
#include <poll.h>
#include <sched.h>
#include <signal.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mount.h>
#include <sys/prctl.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <sys/syscall.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#define GIB UINT64_C(1073741824)
#define MIB UINT64_C(1048576)
#define WORKER_AS (10 * GIB)
#define SUPERVISOR_AS (128 * MIB)
#define ROOT_BYTES (16 * MIB)
#define WORK_BYTES (4 * GIB)
#define ARCHIVE_BYTES (4 * GIB)
#define ENGINE_MAX (512 * MIB)
#define RECEIPT_RESERVE MIB
#define WORKER_CPU 14000
#define SUPERVISOR_CPU 60
#define TRIAL_WALL 3600
#define WORKER_DEADLINE 3540
#define SUPERVISOR_DEADLINE 3580
#define MAX_BINDINGS 32

static uint64_t started_ns, started_real_ns;
static uint64_t control_wall = WORKER_DEADLINE;
static uint64_t worker_as = WORKER_AS, work_bytes = WORK_BYTES;
static unsigned worker_cpu = WORKER_CPU;
static char root_path[PATH_MAX], output_path[PATH_MAX];
static char input_path[PATH_MAX], python_path[PATH_MAX];
static char manifest_sha[65];
static int control_mode;

static uint64_t now_ns(clockid_t clock) {
    struct timespec value;
    if (clock_gettime(clock, &value)) { perror("clock_gettime"); _exit(111); }
    return (uint64_t)value.tv_sec * UINT64_C(1000000000) + value.tv_nsec;
}
static uint64_t cpu_ns(const struct rusage *r) {
    return ((uint64_t)r->ru_utime.tv_sec + r->ru_stime.tv_sec) * UINT64_C(1000000000)
        + ((uint64_t)r->ru_utime.tv_usec + r->ru_stime.tv_usec) * 1000;
}
static void fatal(const char *what) { perror(what); exit(111); }
static void require(int condition, const char *what) {
    if (!condition) { fprintf(stderr, "pro launcher: %s\n", what); exit(111); }
}
static void format(char *out, size_t cap, const char *left, const char *right) {
    int n = snprintf(out, cap, "%s%s", left, right);
    require(n >= 0 && (size_t)n < cap, "path too long");
}
static void write_all(int fd, const void *data, size_t n) {
    const unsigned char *at = data;
    while (n) {
        ssize_t written = write(fd, at, n);
        if (written < 0 && errno == EINTR) continue;
        if (written <= 0) fatal("write");
        at += written; n -= (size_t)written;
    }
}
static void text_file(const char *path, const char *text) {
    int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0600);
    if (fd < 0) fatal(path);
    write_all(fd, text, strlen(text));
    if (close(fd)) fatal("close");
}
static void mkdirs(const char *path) {
    char buffer[PATH_MAX];
    require(strlen(path) < sizeof(buffer), "mkdir path too long");
    strcpy(buffer, path);
    for (char *p = buffer + 1; *p; ++p) if (*p == '/') {
        *p = 0;
        if (mkdir(buffer, 0700) && errno != EEXIST) fatal(buffer);
        *p = '/';
    }
    if (mkdir(buffer, 0700) && errno != EEXIST) fatal(buffer);
}
static void limit(int type, uint64_t soft, uint64_t hard) {
    struct rlimit value = {(rlim_t)soft, (rlim_t)hard};
    if (setrlimit(type, &value)) fatal("setrlimit");
}
static void timer_kill(uint64_t elapsed_seconds) {
    timer_t timer;
    struct sigevent event = {.sigev_notify = SIGEV_SIGNAL, .sigev_signo = SIGKILL};
    if (timer_create(CLOCK_BOOTTIME, &event, &timer)) fatal("timer_create");
    uint64_t deadline = started_ns + elapsed_seconds * UINT64_C(1000000000);
    struct itimerspec at = {.it_value = {
        .tv_sec = (time_t)(deadline / UINT64_C(1000000000)),
        .tv_nsec = (long)(deadline % UINT64_C(1000000000))}};
    if (timer_settime(timer, TIMER_ABSTIME, &at, NULL)) fatal("timer_settime");
}
static void readonly_bind(const char *source, const char *destination) {
    /* Preserve the host's canonical standard-library aliases.  Turning
       /lib -> usr/lib into a directory bind changes /proc/maps paths and
       defeats exact canonical dependency pins despite identical bytes. */
    struct stat link;
    if (lstat(source, &link)) fatal(source);
    if (S_ISLNK(link.st_mode) && !strcmp(source, destination)
        && (!strcmp(source, "/lib") || !strcmp(source, "/lib64")
            || !strcmp(source, "/bin") || !strcmp(source, "/sbin"))) {
        char value[PATH_MAX], target[PATH_MAX], resolved[PATH_MAX], inside[PATH_MAX];
        ssize_t n = readlink(source, value, sizeof(value) - 1);
        if (n < 0) fatal("standard library readlink");
        value[n] = 0;
        require(realpath(source, resolved) != NULL && !strncmp(resolved, "/usr/", 5), "unexpected standard library alias");
        format(inside, sizeof(inside), root_path, resolved);
        require(access(inside, R_OK) == 0, "mount /usr before its library aliases");
        format(target, sizeof(target), root_path, destination);
        if (symlink(value, target)) fatal("preserve standard library alias");
        return;
    }
    struct stat st;
    if (stat(source, &st)) fatal(source);
    char target[PATH_MAX]; format(target, sizeof(target), root_path, destination);
    if (S_ISDIR(st.st_mode)) mkdirs(target);
    else {
        char parent[PATH_MAX]; strcpy(parent, target);
        char *slash = strrchr(parent, '/'); require(slash != NULL, "bind parent");
        *slash = 0; mkdirs(parent);
        int fd = open(target, O_CREAT | O_WRONLY | O_CLOEXEC, 0600);
        if (fd < 0) fatal(target);
        close(fd);
    }
    if (mount(source, target, NULL, MS_BIND | MS_REC, NULL)) fatal("bind mount");
    struct mount_attr attr = {.attr_set = MOUNT_ATTR_RDONLY | MOUNT_ATTR_NOSUID | MOUNT_ATTR_NODEV};
    if (syscall(SYS_mount_setattr, AT_FDCWD, target, AT_RECURSIVE, &attr, sizeof(attr)))
        fatal("recursive readonly bind");
}
static uint64_t input_size(const char *directory, unsigned depth) {
    require(depth < 64, "input directory depth");
    DIR *dir = opendir(directory); if (!dir) fatal(directory);
    uint64_t total = 0; struct dirent *entry;
    while ((entry = readdir(dir))) {
        if (!strcmp(entry->d_name, ".") || !strcmp(entry->d_name, "..")) continue;
        require(strcmp(entry->d_name, ".git") != 0, "a source-only input cannot contain .git");
        char path[PATH_MAX]; int n = snprintf(path, sizeof(path), "%s/%s", directory, entry->d_name);
        require(n > 0 && (size_t)n < sizeof(path), "input path length");
        struct stat st; if (lstat(path, &st)) fatal(path);
        require(!S_ISLNK(st.st_mode), "input symlinks are forbidden");
        if (S_ISDIR(st.st_mode)) total += input_size(path, depth + 1);
        else { require(S_ISREG(st.st_mode), "input must contain only regular files"); total += (uint64_t)st.st_size; }
        require(total <= ENGINE_MAX, "source-only input exceeds 512 MiB");
    }
    closedir(dir); return total;
}
static void setup_namespace(void) {
    uid_t uid = getuid(); gid_t gid = getgid();
    if (unshare(CLONE_NEWUSER)) fatal("unshare user");
    text_file("/proc/self/setgroups", "deny\n");
    char mapping[128]; snprintf(mapping, sizeof(mapping), "0 %u 1\n", uid);
    text_file("/proc/self/uid_map", mapping);
    snprintf(mapping, sizeof(mapping), "0 %u 1\n", gid);
    text_file("/proc/self/gid_map", mapping);
    if (unshare(CLONE_NEWNS | CLONE_NEWPID | CLONE_NEWNET | CLONE_NEWIPC | CLONE_NEWUTS))
        fatal("unshare runtime namespaces");
    if (mount(NULL, "/", NULL, MS_REC | MS_PRIVATE, NULL)) fatal("private mounts");
    char options[160];
    snprintf(options, sizeof(options), "size=%" PRIu64 ",nr_inodes=1024,mode=700", ROOT_BYTES);
    if (mount("tmpfs", root_path, "tmpfs", MS_NOSUID | MS_NODEV, options)) fatal("root tmpfs");
    readonly_bind(input_path, "/engine");
    char bindings[PATH_MAX]; format(bindings, sizeof(bindings), input_path, "/sandbox-mounts.tsv");
    FILE *file = fopen(bindings, "r"); if (!file) fatal(bindings);
    char *line = NULL; size_t capacity = 0; unsigned count = 0;
    while (getline(&line, &capacity, file) >= 0) {
        size_t len = strlen(line);
        require(len && line[len - 1] == '\n', "bindings must end in newline"); line[len - 1] = 0;
        require(++count <= MAX_BINDINGS, "too many dependency mounts");
        char *tab = strchr(line, '\t'); require(tab && !strchr(tab + 1, '\t'), "binding format");
        *tab++ = 0;
        require(line[0] == '/' && tab[0] == '/' && !strstr(tab, ".."), "absolute dependency paths required");
        require(strncmp(tab, "/engine", 7) && strncmp(tab, "/work", 5)
                && strncmp(tab, "/proc", 5) && strcmp(tab, "/"), "reserved dependency mount");
        readonly_bind(line, tab);
    }
    free(line); fclose(file);
    char path[PATH_MAX]; format(path, sizeof(path), root_path, "/work"); mkdirs(path);
    snprintf(options, sizeof(options), "size=%" PRIu64 ",nr_inodes=131072,mode=700", work_bytes);
    if (mount("tmpfs", path, "tmpfs", MS_NOSUID | MS_NODEV, options)) fatal("workspace tmpfs");
    format(path, sizeof(path), root_path, "/proc"); mkdirs(path);
    format(path, sizeof(path), root_path, "/dev"); mkdirs(path);
    format(path, sizeof(path), root_path, "/tmp"); if (symlink("work/tmp", path)) fatal("tmp symlink");
    format(path, sizeof(path), root_path, "/dev/shm"); if (symlink("/work/shm", path)) fatal("shm symlink");
    format(path, sizeof(path), root_path, "/work/tmp"); mkdirs(path);
    format(path, sizeof(path), root_path, "/work/shm"); mkdirs(path);
    if (mount(NULL, root_path, NULL, MS_REMOUNT | MS_RDONLY | MS_NOSUID | MS_NODEV, NULL))
        fatal("readonly runtime root");
}
/* Deny process creation rather than inferring a process tree from samples. */
#define BLOCK(n) BPF_JUMP(BPF_JMP | BPF_JEQ | BPF_K, (n), 0, 1), BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_ERRNO | EPERM)
static void seccomp_no_escape(void) {
    struct sock_filter code[] = {
        BPF_STMT(BPF_LD | BPF_W | BPF_ABS, offsetof(struct seccomp_data, arch)),
        BPF_JUMP(BPF_JMP | BPF_JEQ | BPF_K, AUDIT_ARCH_X86_64, 1, 0),
        BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_KILL_PROCESS),
        BPF_STMT(BPF_LD | BPF_W | BPF_ABS, offsetof(struct seccomp_data, nr)),
        BPF_JUMP(BPF_JMP | BPF_JGE | BPF_K, 0x40000000, 0, 1),
        BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_KILL_PROCESS),
        BLOCK(SYS_fork), BLOCK(SYS_vfork), BLOCK(SYS_clone), BLOCK(SYS_clone3),
        BLOCK(SYS_unshare), BLOCK(SYS_setns), BLOCK(SYS_mount), BLOCK(SYS_umount2),
        BLOCK(SYS_pivot_root), BLOCK(SYS_chroot), BLOCK(SYS_mount_setattr),
        BLOCK(SYS_open_tree), BLOCK(SYS_move_mount), BLOCK(SYS_fsopen),
        BLOCK(SYS_fsconfig), BLOCK(SYS_fsmount), BLOCK(SYS_fspick),
        BLOCK(SYS_setrlimit), BLOCK(SYS_prlimit64), BLOCK(SYS_sched_setaffinity),
        BLOCK(SYS_capset), BLOCK(SYS_ptrace), BLOCK(SYS_process_vm_readv),
        BLOCK(SYS_process_vm_writev), BLOCK(SYS_socket), BLOCK(SYS_socketpair),
        BLOCK(SYS_bpf), BLOCK(SYS_perf_event_open), BLOCK(SYS_userfaultfd),
        BLOCK(SYS_open_by_handle_at), BLOCK(SYS_fanotify_init), BLOCK(SYS_io_uring_setup),
        BLOCK(SYS_timer_create), BLOCK(SYS_timer_settime), BLOCK(SYS_timer_delete),
        BLOCK(SYS_setitimer), BLOCK(SYS_alarm), BLOCK(SYS_clock_settime),
        BLOCK(SYS_mknod), BLOCK(SYS_mknodat), BLOCK(SYS_kexec_load),
        BLOCK(SYS_memfd_create), BLOCK(SYS_shmget), BLOCK(SYS_shmat),
        BLOCK(SYS_msgget), BLOCK(SYS_semget),
        BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_ALLOW)
    };
    struct sock_fprog program = {.len = (unsigned short)(sizeof(code) / sizeof(code[0])), .filter = code};
    if (prctl(PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0)) fatal("no new privileges");
    if (prctl(PR_SET_SECCOMP, SECCOMP_MODE_FILTER, &program)) fatal("seccomp");
}
static void child_run(int archive_fd, int log_fd, int null_fd, int supervisor_pidfd, cpu_set_t *affinity) {
    if (prctl(PR_SET_PDEATHSIG, SIGKILL)) fatal("parent death signal");
    /* PID1 sees getppid()==0, so the usual numeric-parent check is invalid.
       This pidfd was opened before fork and detects a parent death that
       raced installation of PDEATHSIG.  A subsequent death sends SIGKILL. */
    struct pollfd parent = {.fd = supervisor_pidfd, .events = POLLIN};
    int alive = poll(&parent, 1, 0);
    if (alive < 0) fatal("supervisor pidfd poll");
    require(alive == 0, "supervisor died before parent-death guard");
    if (sched_setaffinity(0, sizeof(*affinity), affinity)) fatal("worker affinity");
    limit(RLIMIT_AS, worker_as, worker_as);
    limit(RLIMIT_CPU, worker_cpu, worker_cpu);
    limit(RLIMIT_FSIZE, work_bytes, work_bytes);
    limit(RLIMIT_CORE, 0, 0); limit(RLIMIT_NOFILE, 256, 256);
    limit(RLIMIT_MEMLOCK, 0, 0); limit(RLIMIT_MSGQUEUE, 0, 0);
    limit(RLIMIT_STACK, 8 * MIB, 8 * MIB);
    char proc[PATH_MAX]; format(proc, sizeof(proc), root_path, "/proc");
    if (mount("proc", proc, "proc", MS_RDONLY | MS_NOSUID | MS_NODEV | MS_NOEXEC, NULL)) fatal("private proc");
    if (chdir(root_path) || chroot(".") || chdir("/work")) fatal("chroot");
    /* Copy the export descriptor first: original fds may include 0,1,2,3. */
    int export_copy = fcntl(archive_fd, F_DUPFD_CLOEXEC, 10);
    if (export_copy < 0) fatal("archive dup");
    if (dup2(null_fd, 0) < 0 || dup2(log_fd, 1) < 0 || dup2(log_fd, 2) < 0 || dup2(export_copy, 3) < 0)
        fatal("worker descriptors");
    if (syscall(SYS_close_range, 4, UINT_MAX, 0)) fatal("close inherited descriptors");
    struct __user_cap_header_struct header = {_LINUX_CAPABILITY_VERSION_3, 0};
    struct __user_cap_data_struct data[2] = {{0}, {0}};
    if (syscall(SYS_capset, &header, data)) fatal("drop capabilities");
    if (clearenv()) fatal("clear environment");
    const char *names[] = {"OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                          "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", NULL};
    for (unsigned i = 0; names[i]; ++i) setenv(names[i], "1", 1);
    setenv("TMPDIR", "/work/tmp", 1);
    setenv("PATH", "/usr/bin:/bin", 1); setenv("TZ", "UTC", 1);
    setenv("LC_ALL", "C.UTF-8", 1); setenv("PYTHONHASHSEED", "0", 1);
    setenv("PYTHONDONTWRITEBYTECODE", "1", 1); setenv("PYTHONNOUSERSITE", "1", 1);
    setenv("PYTHONPATH", "/deps", 1); setenv("PRO_MANIFEST_SHA256", manifest_sha, 1);
    setenv("PRO_CONTROL_MODE", control_mode ? "1" : "0", 1);
    char number[64]; snprintf(number, sizeof(number), "%" PRIu64, started_ns);
    setenv("PRO_DISCLOSURE_BOOTTIME_NS", number, 1);
    snprintf(number, sizeof(number), "%" PRIu64, started_real_ns);
    setenv("PRO_DISCLOSURE_REALTIME_NS", number, 1);
    /* The supervisor's POSIX timer is the hard wall guard.  A POSIX timer
       installed here would be removed by exec; do not claim it survives. */
    seccomp_no_escape();
    execl(python_path, python_path, "-S", "-B", "-X", "pycache_prefix=/work/pycache",
          "/engine/algorithms/sp_general_trial_20261204/pro_runtime.py", (char *)NULL);
    fatal("exec frozen Python");
}
static uint64_t rss_bytes(pid_t pid) {
    char path[64]; snprintf(path, sizeof(path), "/proc/%ld/statm", (long)pid);
    FILE *file = fopen(path, "r"); if (!file) return 0;
    unsigned long long size, resident;
    int n = fscanf(file, "%llu %llu", &size, &resident); fclose(file);
    return n == 2 ? resident * (uint64_t)sysconf(_SC_PAGESIZE) : 0;
}
static void copy_failure_log(void) {
    char source[PATH_MAX], destination[PATH_MAX];
    format(source, sizeof(source), root_path, "/work/trial.log");
    format(destination, sizeof(destination), output_path, "/failure-tail.log");
    int in = open(source, O_RDONLY | O_CLOEXEC); if (in < 0) return;
    struct stat st; if (fstat(in, &st)) { close(in); return; }
    if (st.st_size > 65536) lseek(in, st.st_size - 65536, SEEK_SET);
    int out = open(destination, O_CREAT | O_WRONLY | O_TRUNC | O_CLOEXEC, 0600);
    if (out < 0) { close(in); return; }
    char buffer[8192]; ssize_t n;
    while ((n = read(in, buffer, sizeof(buffer))) > 0) write_all(out, buffer, (size_t)n);
    close(in); close(out);
}
int main(int argc, char **argv) {
    started_ns = now_ns(CLOCK_BOOTTIME); started_real_ns = now_ns(CLOCK_REALTIME);
    struct rusage initial; if (getrusage(RUSAGE_SELF, &initial)) fatal("initial usage");
    /* The supervisor is already AS-bounded while preparing the namespace.
       Only its child later raises the soft limit, within this finite hard
       ceiling; the supervisor lowers its own hard limit immediately. */
    limit(RLIMIT_AS, SUPERVISOR_AS, WORKER_AS);
    limit(RLIMIT_CPU, SUPERVISOR_CPU, WORKER_CPU);
    require(argc == 6 || argc == 10,
        "usage: launcher INPUT_ROOT NEW_OUTPUT_DIR PYTHON_ABSOLUTE MANIFEST_SHA256 formal|control [wall worker_AS tmpfs_bytes worker_CPU]");
    require(realpath(argv[1], input_path) != NULL, "input root does not exist");
    require(argv[2][0] == '/' && strlen(argv[2]) < sizeof(output_path), "absolute output path required");
    strcpy(output_path, argv[2]);
    require(argv[3][0] == '/' && strlen(argv[3]) < sizeof(python_path), "absolute Python path required");
    strcpy(python_path, argv[3]);
    require(strlen(argv[4]) == 64 && strspn(argv[4], "0123456789abcdef") == 64, "manifest SHA256 required");
    strcpy(manifest_sha, argv[4]);
    control_mode = !strcmp(argv[5], "control");
    require(control_mode || !strcmp(argv[5], "formal"), "mode must be formal or control");
    if (argc == 10) {
        require(control_mode, "resource overrides are synthetic-controls only");
        char *end;
        control_wall = strtoull(argv[6], &end, 10); require(!*end && control_wall > 0 && control_wall <= WORKER_DEADLINE, "control wall");
        worker_as = strtoull(argv[7], &end, 10); require(!*end && worker_as >= 32 * MIB && worker_as <= WORKER_AS, "control AS");
        work_bytes = strtoull(argv[8], &end, 10); require(!*end && work_bytes >= MIB && work_bytes <= WORK_BYTES, "control tmpfs");
        worker_cpu = strtoul(argv[9], &end, 10); require(!*end && worker_cpu > 0 && worker_cpu <= WORKER_CPU, "control CPU");
    }
    uint64_t engine_bytes = input_size(input_path, 0);
    if (mkdir(output_path, 0700)) fatal("new output directory required");
    char started[PATH_MAX]; format(started, sizeof(started), output_path, "/STARTED.json");
    char status[4096];
    snprintf(status, sizeof(status),
        "{\"status\":\"started_not_accepted\",\"control_mode\":%s,\"disclosure_boottime_ns\":%" PRIu64
        ",\"disclosure_realtime_ns\":%" PRIu64 ",\"input_manifest_sha256\":\"%s\",\"engine_bytes\":%" PRIu64 "}\n",
        control_mode ? "true" : "false", started_ns, started_real_ns, manifest_sha, engine_bytes);
    text_file(started, status);
    format(root_path, sizeof(root_path), output_path, "/.runtime-root"); mkdirs(root_path);
    cpu_set_t original, selected; CPU_ZERO(&selected);
    if (sched_getaffinity(0, sizeof(original), &original)) fatal("get affinity");
    require(CPU_COUNT(&original) <= 4, "launch through a frozen taskset affinity of at most four cores before disclosure");
    unsigned cores = 0;
    for (unsigned i = 0; i < CPU_SETSIZE && cores < 4; ++i) if (CPU_ISSET(i, &original)) { CPU_SET(i, &selected); ++cores; }
    require(cores > 0, "no available CPU");
    if (sched_setaffinity(0, sizeof(selected), &selected)) fatal("supervisor affinity");
    setup_namespace();
    int channel[2]; if (pipe2(channel, O_CLOEXEC | O_NONBLOCK)) fatal("archive pipe");
    int null_fd = open("/dev/null", O_RDONLY | O_CLOEXEC); if (null_fd < 0) fatal("null input");
    char log_path[PATH_MAX]; format(log_path, sizeof(log_path), root_path, "/work/trial.log");
    int log_fd = open(log_path, O_CREAT | O_WRONLY | O_TRUNC | O_CLOEXEC, 0600); if (log_fd < 0) fatal("trial log");
    char archive_path[PATH_MAX]; format(archive_path, sizeof(archive_path), output_path, "/result.tar");
    int archive_fd = open(archive_path, O_CREAT | O_WRONLY | O_EXCL | O_CLOEXEC, 0600); if (archive_fd < 0) fatal("archive output");
    int supervisor_pidfd = syscall(SYS_pidfd_open, getpid(), 0);
    if (supervisor_pidfd < 0) fatal("supervisor pidfd");
    pid_t child = fork(); if (child < 0) fatal("single worker fork");
    if (!child) {
        close(channel[0]);
        int flags = fcntl(channel[1], F_GETFL); if (flags < 0 || fcntl(channel[1], F_SETFL, flags & ~O_NONBLOCK)) fatal("blocking export pipe");
        child_run(channel[1], log_fd, null_fd, supervisor_pidfd, &selected);
    }
    close(channel[1]); close(log_fd); close(null_fd); close(supervisor_pidfd);
    limit(RLIMIT_AS, SUPERVISOR_AS, SUPERVISOR_AS); limit(RLIMIT_CPU, SUPERVISOR_CPU, SUPERVISOR_CPU);
    limit(RLIMIT_FSIZE, ARCHIVE_BYTES, ARCHIVE_BYTES); limit(RLIMIT_CORE, 0, 0);
    timer_kill(control_mode ? control_wall + 10 : SUPERVISOR_DEADLINE);
    uint64_t archive_size = 0, sampled_rss = 0, sample_count = 0, disk_peak = 0;
    uint64_t last_notice = started_ns; int wait_status = 0, finished = 0, eof = 0, violation = 0;
    struct rusage child_usage = {0};
    char workspace[PATH_MAX]; format(workspace, sizeof(workspace), root_path, "/work");
    while (!finished || !eof) {
        char buffer[65536]; ssize_t n;
        while ((n = read(channel[0], buffer, sizeof(buffer))) > 0) {
            if (archive_size + (uint64_t)n > ARCHIVE_BYTES) { violation = 1; kill(child, SIGKILL); break; }
            write_all(archive_fd, buffer, (size_t)n); archive_size += (uint64_t)n;
        }
        if (!n) eof = 1;
        else if (n < 0 && errno != EAGAIN && errno != EINTR) fatal("archive read");
        if (!finished) {
            pid_t got = wait4(child, &wait_status, WNOHANG, &child_usage);
            if (got < 0) fatal("wait4");
            if (got == child) finished = 1;
        }
        uint64_t simultaneous = rss_bytes(getpid()) + (finished ? 0 : rss_bytes(child));
        if (simultaneous > sampled_rss) sampled_rss = simultaneous;
        ++sample_count;
        struct statvfs fs;
        if (statvfs(workspace, &fs)) fatal("workspace statvfs");
        uint64_t occupied = (uint64_t)(fs.f_blocks - fs.f_bfree) * fs.f_frsize;
        if (occupied > disk_peak) disk_peak = occupied;
        uint64_t elapsed = now_ns(CLOCK_BOOTTIME) - started_ns;
        if (elapsed > control_wall * UINT64_C(1000000000) && !finished) { violation = 1; kill(child, SIGKILL); }
        if (now_ns(CLOCK_BOOTTIME) - last_notice >= UINT64_C(30000000000)) {
            fprintf(stdout, "bounded trial: elapsed_ns=%" PRIu64 " simultaneous_RSS_sample=%" PRIu64 " tmpfs_allocated=%" PRIu64 "\n", elapsed, simultaneous, occupied);
            fflush(stdout); last_notice = now_ns(CLOCK_BOOTTIME);
        }
        if (!finished || !eof) {
            struct pollfd pollfd = {.fd = channel[0], .events = POLLIN | POLLHUP};
            if (eof) poll(NULL, 0, 100);
            else poll(&pollfd, 1, 100);
        }
    }
    close(channel[0]); if (fsync(archive_fd)) fatal("archive fsync"); close(archive_fd);
    uint64_t completed_ns = now_ns(CLOCK_BOOTTIME), elapsed_ns = completed_ns - started_ns;
    struct rusage supervisor_usage; if (getrusage(RUSAGE_SELF, &supervisor_usage)) fatal("final usage");
    /* Include the whole current process CPU, including any pre-entry exec
       wrapper work; this is conservative rather than subtracting it. */
    uint64_t supervisor_cpu_ns = cpu_ns(&supervisor_usage);
    uint64_t total_cpu_ns = supervisor_cpu_ns + cpu_ns(&child_usage);
    int exit_code = WIFEXITED(wait_status) ? WEXITSTATUS(wait_status) : -1;
    int signal_code = WIFSIGNALED(wait_status) ? WTERMSIG(wait_status) : 0;
    int passed = !violation && exit_code == 0 && archive_size > 0
        && elapsed_ns <= UINT64_C(3600000000000) && total_cpu_ns <= UINT64_C(14400000000000);
    if (!passed) copy_failure_log();
    snprintf(status, sizeof(status),
        "{\"status\":\"%s\",\"control_mode\":%s,\"scientific_gate_award\":0,"
        "\"input_manifest_sha256\":\"%s\",\"disclosure_boottime_ns\":%" PRIu64
        ",\"disclosure_realtime_ns\":%" PRIu64 ",\"completed_boottime_ns\":%" PRIu64
        ",\"elapsed_ns\":%" PRIu64 ",\"worker_cpu_ns\":%" PRIu64
        ",\"supervisor_cpu_ns\":%" PRIu64 ",\"aggregate_cpu_ns\":%" PRIu64
        ",\"worker_exit_code\":%d,\"worker_signal\":%d,\"enforcement_violation\":%s,"
        "\"available_cores\":%u,\"exact_process_count\":2,\"fork_and_clone_denied\":true,"
        "\"worker_AS_hard_bytes\":%" PRIu64 ",\"supervisor_AS_hard_bytes\":%" PRIu64
        ",\"aggregate_RSS_hard_upper_bytes\":%" PRIu64
        ",\"aggregate_RSS_plus_tmpfs_hard_upper_bytes\":%" PRIu64
        ",\"root_metadata_tmpfs_hard_bytes\":%" PRIu64
        ",\"simultaneous_RSS_sample_peak_lower_bytes\":%" PRIu64 ",\"sample_count\":%" PRIu64
        ",\"workspace_tmpfs_hard_bytes\":%" PRIu64 ",\"workspace_allocated_sample_peak_bytes\":%" PRIu64
        ",\"archive_hard_bytes\":%" PRIu64 ",\"archive_bytes\":%" PRIu64
        ",\"engine_bytes\":%" PRIu64 ",\"task_data_hard_upper_bytes\":%" PRIu64
        ",\"worker_CPU_hard_seconds\":%u,\"supervisor_CPU_hard_seconds\":%u,"
        "\"worker_deadline_seconds\":%" PRIu64 ",\"private_network_and_PID_namespaces\":true,"
        "\"memory_accounting\":\"simultaneous two-process RSS plus both bounded private tmpfs mounts; unmapped external read-only dependency page cache and kernel slab are not called process RSS; this is a hard upper bound, not an exact cgroup or physical-memory peak\","
        "\"measurement_boundary\":\"launcher entry through verified-output archive fsync; every scientific stage and checker must execute in the sole worker; no external agent tool work is admitted\"}\n",
        passed ? "bounded_runtime_completed" : "failed_not_accepted", control_mode ? "true" : "false",
        manifest_sha, started_ns, started_real_ns, completed_ns, elapsed_ns,
        cpu_ns(&child_usage), supervisor_cpu_ns, total_cpu_ns, exit_code, signal_code,
        violation ? "true" : "false", cores, worker_as, SUPERVISOR_AS,
        worker_as + SUPERVISOR_AS, worker_as + SUPERVISOR_AS + work_bytes + ROOT_BYTES, ROOT_BYTES,
        sampled_rss, sample_count, work_bytes, disk_peak, ARCHIVE_BYTES, archive_size,
        engine_bytes, work_bytes + ARCHIVE_BYTES + ENGINE_MAX + ROOT_BYTES + RECEIPT_RESERVE,
        worker_cpu, SUPERVISOR_CPU, control_wall);
    char receipt[PATH_MAX]; format(receipt, sizeof(receipt), output_path, "/RESOURCE_RECEIPT.json");
    text_file(receipt, status); fputs(status, stdout); fflush(stdout);
    /* The private mounts disappear with this final process.  The empty host
       mount-point directory is harmless; no generated files escape it. */
    return passed ? 0 : 1;
}
