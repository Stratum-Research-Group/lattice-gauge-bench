#ifndef SU2_PROVENANCE_H
#define SU2_PROVENANCE_H

#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdbool.h>
#include <unistd.h>

#ifndef SU2_GIT_HEAD
#define SU2_GIT_HEAD ""
#endif
#ifndef SU2_GIT_DIRTY
#define SU2_GIT_DIRTY ""
#endif
#ifndef SU2_BACKEND
#define SU2_BACKEND "cpu"
#endif

typedef struct {
    char exe_sha[65];
    char git_head[65];
    char git_dirty[16];
} SU2Provenance;

static inline void su2_run_cmd_first_line(const char *cmd, char *out, size_t cap) {
    out[0] = '\0';
    FILE *pf = popen(cmd, "r");
    if (!pf) return;
    if (fgets(out, (int)cap, pf)) {
        size_t n = strlen(out);
        while (n > 0 && (out[n - 1] == '\n' || out[n - 1] == '\r')) out[--n] = '\0';
    }
    pclose(pf);
}

static inline void su2_init_provenance(SU2Provenance *prov) {
    strcpy(prov->exe_sha, "unestablished");
    /* Resolve /proc/self/exe in THIS process before popen(), because inside
     * popen("sha256sum /proc/self/exe") /proc/self/exe refers to sha256sum itself! */
    char exe_path[4096];
    ssize_t elen = readlink("/proc/self/exe", exe_path, sizeof(exe_path) - 1);
    if (elen > 0) {
        exe_path[elen] = '\0';
        char cmd[4200];
        /* Single-quote escape is safe for paths without single quotes. */
        if (strchr(exe_path, '\'') == NULL) {
            snprintf(cmd, sizeof(cmd), "sha256sum '%s' 2>/dev/null", exe_path);
            FILE *pf = popen(cmd, "r");
            if (pf) {
                char buf[128];
                if (fgets(buf, sizeof(buf), pf) && strlen(buf) >= 64) {
                    memcpy(prov->exe_sha, buf, 64);
                    prov->exe_sha[64] = '\0';
                }
                pclose(pf);
            }
        }
    }

    if (SU2_GIT_HEAD[0] != '\0') {
        snprintf(prov->git_head, sizeof(prov->git_head), "%s", SU2_GIT_HEAD);
    } else {
        su2_run_cmd_first_line("git rev-parse HEAD 2>/dev/null", prov->git_head, sizeof(prov->git_head));
        if (prov->git_head[0] == '\0') strcpy(prov->git_head, "unestablished");
    }

    if (SU2_GIT_DIRTY[0] != '\0') {
        snprintf(prov->git_dirty, sizeof(prov->git_dirty), "%s", SU2_GIT_DIRTY);
    } else {
        char probe[64];
        FILE *gf = popen("git status --porcelain 2>/dev/null", "r");
        if (!gf) {
            strcpy(prov->git_dirty, "unestablished");
        } else {
            int has_output = (fgets(probe, sizeof(probe), gf) != NULL && probe[0] != '\0');
            int rc = pclose(gf);
            strcpy(prov->git_dirty, rc != 0 ? "unestablished" : (has_output ? "true" : "false"));
        }
    }
}

/* JSON-escape a string defensively (handles quotes and backslashes in paths/argv). */
static inline void su2_fprint_json_str(FILE *mf, const char *s) {
    fputc('"', mf);
    for (const char *p = s; *p; ++p) {
        if (*p == '"' || *p == '\\') { fputc('\\', mf); fputc(*p, mf); }
        else if (*p == '\n') fputs("\\n", mf);
        else if (*p == '\r') fputs("\\r", mf);
        else if (*p == '\t') fputs("\\t", mf);
        else fputc(*p, mf);
    }
    fputc('"', mf);
}

/* Atomic <out_path>.meta writer: temp file -> fflush -> fsync -> fclose -> rename. */
static inline int su2_write_chunk_meta_atomic(
    const SU2Provenance *prov,
    const char *format,
    const char *out_path,
    const char *status,
    int n_meas_completed,
    int n_meas_target,
    double elapsed_s,
    int argc, char **argv,
    int Lt, int L, double beta,
    int stride, int burn_in, int n_or,
    uint64_t seed) {
    size_t mlen = strlen(out_path) + 6;
    size_t tlen = mlen + 4;
    char *meta_path = (char *)malloc(mlen);
    char *tmp_path = (char *)malloc(tlen);
    if (!meta_path || !tmp_path) { free(meta_path); free(tmp_path); return 0; }
    snprintf(meta_path, mlen, "%s.meta", out_path);
    snprintf(tmp_path, tlen, "%s.tmp", meta_path);

    FILE *mf = fopen(tmp_path, "w");
    if (!mf) { free(meta_path); free(tmp_path); return 0; }

    fprintf(mf, "{\n");
    fprintf(mf, "  \"format\": "); su2_fprint_json_str(mf, format); fprintf(mf, ",\n");
    fprintf(mf, "  \"status\": "); su2_fprint_json_str(mf, status); fprintf(mf, ",\n");
    fprintf(mf, "  \"n_meas_completed\": %d,\n", n_meas_completed);
    fprintf(mf, "  \"n_meas\": %d,\n", n_meas_target);
    fprintf(mf, "  \"elapsed_s\": %.3f,\n", elapsed_s);
    fprintf(mf, "  \"out_path\": "); su2_fprint_json_str(mf, out_path); fprintf(mf, ",\n");
    fprintf(mf, "  \"git_head\": "); su2_fprint_json_str(mf, prov->git_head); fprintf(mf, ",\n");
    fprintf(mf, "  \"git_dirty\": "); su2_fprint_json_str(mf, prov->git_dirty); fprintf(mf, ",\n");
    fprintf(mf, "  \"binary_sha256\": "); su2_fprint_json_str(mf, prov->exe_sha); fprintf(mf, ",\n");
    fprintf(mf, "  \"backend\": "); su2_fprint_json_str(mf, SU2_BACKEND); fprintf(mf, ",\n");
    fprintf(mf, "  \"Lt\": %d, \"L\": %d, \"beta\": %.17g,\n", Lt, L, beta);
    fprintf(mf, "  \"meas_stride\": %d, \"burn_in\": %d, \"n_or\": %d,\n", stride, burn_in, n_or);
    fprintf(mf, "  \"seed\": \"0x%016llx\",\n", (unsigned long long)seed);
    fprintf(mf, "  \"argv\": [");
    for (int i = 0; i < argc; ++i) {
        if (i) fputs(", ", mf);
        su2_fprint_json_str(mf, argv[i]);
    }
    fprintf(mf, "]\n}\n");

    int ok = (fflush(mf) == 0 && fsync(fileno(mf)) == 0 && fclose(mf) == 0 &&
              rename(tmp_path, meta_path) == 0);
    if (!ok) remove(tmp_path);
    free(meta_path);
    free(tmp_path);
    return ok;
}

#endif /* SU2_PROVENANCE_H */
