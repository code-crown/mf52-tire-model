#ifndef CSV_IO_H
#define CSV_IO_H

#include <stdio.h>
#include <stdlib.h>

#define CSV_NCOLS   32
#define CSV_MAXROWS 50000

// column indices of the input file
enum {
    TIME, REF_AX, REF_AY, REF_BETA, REF_YAW_RATE, REF_V,
    REF_CAMBER_FL, REF_CAMBER_FR, REF_CAMBER_RL, REF_CAMBER_RR,
    REF_FX_FL, REF_FX_FR, REF_FX_RL, REF_FX_RR,
    REF_FY_FL, REF_FY_FR, REF_FY_RL, REF_FY_RR,
    STEERING_WHEEL_ANGLE, MOTION_MODE,
    CAMBER_TARGET_FL, CAMBER_TARGET_FR, CAMBER_TARGET_RL, CAMBER_TARGET_RR,
    PID_FL, PID_FR, PID_RL, PID_RR,
    U_CAMBER_FL, U_CAMBER_FR, U_CAMBER_RL, U_CAMBER_RR
};

// reads the csv file into the caller-provided array (header line is skipped)
// returns the number of data rows, or -1 on error
// rows beyond max_rows are ignored
static long read_csv(const char *path, double (*d)[CSV_NCOLS], long max_rows) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return -1; }

    char line[4096];
    if (!fgets(line, sizeof line, f)) { fclose(f); return -1; }   // skip header

    long n = 0;
    while (n < max_rows && fgets(line, sizeof line, f)) {
        char *p = line;
        // parse one value per column, skip the comma after each value
        for (int c = 0; c < CSV_NCOLS; c++)
            d[n][c] = strtod(p, &p), p += (*p == ',');
        n++;
    }
    fclose(f);
    return n;
}

#endif