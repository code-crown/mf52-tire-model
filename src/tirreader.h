#ifndef TIR_READER_H
#define TIR_READER_H

/*
 * tir_reader.h
 *
 * reads an mf5.2 .tir file (carmaker format) and writes the values
 * into an mf52_param struct.
 *
 * prerequisite: mf52_param must be defined before this header is included.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <ctype.h>

#include "mf52.h"

/* ------------------------------------------------------------------------- */
/* mapping table: key in the .tir file -> field in the struct                 */
/* ------------------------------------------------------------------------- */

typedef struct {
    const char *key;
    size_t      offset;
} tir_entry;

#define TIR_ENTRY(key, field) { key, offsetof(mf52_param, field) }

static const tir_entry tir_table[] = {
    /* model */
    TIR_ENTRY("Model.LONGVL", longvl),

    /* dimension */
    TIR_ENTRY("Dim.UNLOADED_RADIUS", r0),

    /* vertical */
    TIR_ENTRY("Vertical.VERTICAL_STIFFNESS", cz),
    TIR_ENTRY("Vertical.BREFF", breff),
    TIR_ENTRY("Vertical.DREFF", dreff),
    TIR_ENTRY("Vertical.FREFF", freff),
    TIR_ENTRY("Vertical.FNOMIN", fz0),

    /* ranges */
    TIR_ENTRY("Range.KPUMIN", kpumin),
    TIR_ENTRY("Range.KPUMAX", kpumax),
    TIR_ENTRY("Range.ALPMIN", alpmin),
    TIR_ENTRY("Range.ALPMAX", alpmax),
    TIR_ENTRY("Range.CAMMIN", cammin),
    TIR_ENTRY("Range.CAMMAX", cammax),
    TIR_ENTRY("Range.FZMIN", fzmin),
    TIR_ENTRY("Range.FZMAX", fzmax),

    /* scaling */
    TIR_ENTRY("Scale.LFZO", lfz0), // in case it is written with a zero instead of "o" 
    TIR_ENTRY("Scale.LFZ0", lfz0),
    TIR_ENTRY("Scale.LCX", lcx),
    TIR_ENTRY("Scale.LMUX", lmux),
    TIR_ENTRY("Scale.LEX", lex),
    TIR_ENTRY("Scale.LKX", lkx),
    TIR_ENTRY("Scale.LHX", lhx),
    TIR_ENTRY("Scale.LVX", lvx),
    TIR_ENTRY("Scale.LGAX", lgax),
    TIR_ENTRY("Scale.LCY", lcy),
    TIR_ENTRY("Scale.LMUY", lmuy),
    TIR_ENTRY("Scale.LEY", ley),
    TIR_ENTRY("Scale.LKY", lky),
    TIR_ENTRY("Scale.LHY", lhy),
    TIR_ENTRY("Scale.LVY", lvy),
    TIR_ENTRY("Scale.LGAY", lgay),
    TIR_ENTRY("Scale.LTR", ltr),
    TIR_ENTRY("Scale.LRES", lres),
    TIR_ENTRY("Scale.LGAZ", lgaz),
    TIR_ENTRY("Scale.LXAL", lxal),
    TIR_ENTRY("Scale.LYKA", lyka),
    TIR_ENTRY("Scale.LVYKA", lvyka),
    TIR_ENTRY("Scale.LS", ls),
    TIR_ENTRY("Scale.LSGKP", lsgkp),
    TIR_ENTRY("Scale.LSGAL", lsgal),
    TIR_ENTRY("Scale.LGYR", lgyr),
    TIR_ENTRY("Scale.LMX", lmx),
    TIR_ENTRY("Scale.LVMX", lvmx),
    TIR_ENTRY("Scale.LMY", lmy),

    // longitudinal: pure slip
    TIR_ENTRY("Long.PCX1", pcx1),
    TIR_ENTRY("Long.PDX1", pdx1),
    TIR_ENTRY("Long.PDX2", pdx2),
    TIR_ENTRY("Long.PDX3", pdx3),
    TIR_ENTRY("Long.PEX1", pex1),
    TIR_ENTRY("Long.PEX2", pex2),
    TIR_ENTRY("Long.PEX3", pex3),
    TIR_ENTRY("Long.PEX4", pex4),
    TIR_ENTRY("Long.PKX1", pkx1),
    TIR_ENTRY("Long.PKX2", pkx2),
    TIR_ENTRY("Long.PKX3", pkx3),
    TIR_ENTRY("Long.PHX1", phx1),
    TIR_ENTRY("Long.PHX2", phx2),
    TIR_ENTRY("Long.PVX1", pvx1),
    TIR_ENTRY("Long.PVX2", pvx2),

    // longitudinal: combined slip
    TIR_ENTRY("Long.RBX1", rbx1),
    TIR_ENTRY("Long.RBX2", rbx2),
    TIR_ENTRY("Long.RCX1", rcx1),
    TIR_ENTRY("Long.REX1", rex1),
    TIR_ENTRY("Long.REX2", rex2),
    TIR_ENTRY("Long.RHX1", rhx1),

    // relaxation (longitudinal)
    TIR_ENTRY("Long.PTX1", ptx1),
    TIR_ENTRY("Long.PTX2", ptx2),
    TIR_ENTRY("Long.PTX3", ptx3),

    // overturning
    TIR_ENTRY("OverTurn.QSX1", qsx1),
    TIR_ENTRY("OverTurn.QSX2", qsx2),
    TIR_ENTRY("OverTurn.QSX3", qsx3),

    /* lateral: pure slip */
    TIR_ENTRY("Lat.PCY1", pcy1),
    TIR_ENTRY("Lat.PDY1", pdy1),
    TIR_ENTRY("Lat.PDY2", pdy2),
    TIR_ENTRY("Lat.PDY3", pdy3),
    TIR_ENTRY("Lat.PEY1", pey1),
    TIR_ENTRY("Lat.PEY2", pey2),
    TIR_ENTRY("Lat.PEY3", pey3),
    TIR_ENTRY("Lat.PEY4", pey4),
    TIR_ENTRY("Lat.PKY1", pky1),
    TIR_ENTRY("Lat.PKY2", pky2),
    TIR_ENTRY("Lat.PKY3", pky3),
    TIR_ENTRY("Lat.PHY1", phy1),
    TIR_ENTRY("Lat.PHY2", phy2),
    TIR_ENTRY("Lat.PHY3", phy3),
    TIR_ENTRY("Lat.PVY1", pvy1),
    TIR_ENTRY("Lat.PVY2", pvy2),
    TIR_ENTRY("Lat.PVY3", pvy3),
    TIR_ENTRY("Lat.PVY4", pvy4),

    /* lateral: combined slip */
    TIR_ENTRY("Lat.RBY1", rby1),
    TIR_ENTRY("Lat.RBY2", rby2),
    TIR_ENTRY("Lat.RBY3", rby3),
    TIR_ENTRY("Lat.RCY1", rcy1),
    TIR_ENTRY("Lat.REY1", rey1),
    TIR_ENTRY("Lat.REY2", rey2),
    TIR_ENTRY("Lat.RHY1", rhy1),
    TIR_ENTRY("Lat.RHY2", rhy2),
    TIR_ENTRY("Lat.RVY1", rvy1),
    TIR_ENTRY("Lat.RVY2", rvy2),
    TIR_ENTRY("Lat.RVY3", rvy3),
    TIR_ENTRY("Lat.RVY4", rvy4),
    TIR_ENTRY("Lat.RVY5", rvy5),
    TIR_ENTRY("Lat.RVY6", rvy6),

    /* relaxation (lateral) */
    TIR_ENTRY("Lat.PTY1", pty1),
    TIR_ENTRY("Lat.PTY2", pty2),

    /* rolling */
    TIR_ENTRY("Roll.QSY1", qsy1),
    TIR_ENTRY("Roll.QSY2", qsy2),
    TIR_ENTRY("Roll.QSY3", qsy3),
    TIR_ENTRY("Roll.QSY4", qsy4),

    /* aligning: pure slip */
    TIR_ENTRY("Align.QBZ1", qbz1),
    TIR_ENTRY("Align.QBZ2", qbz2),
    TIR_ENTRY("Align.QBZ3", qbz3),
    TIR_ENTRY("Align.QBZ4", qbz4),
    TIR_ENTRY("Align.QBZ5", qbz5),
    TIR_ENTRY("Align.QBZ9", qbz9),
    TIR_ENTRY("Align.QBZ10", qbz10),
    TIR_ENTRY("Align.QCZ1", qcz1),
    TIR_ENTRY("Align.QDZ1", qdz1),
    TIR_ENTRY("Align.QDZ2", qdz2),
    TIR_ENTRY("Align.QDZ3", qdz3),
    TIR_ENTRY("Align.QDZ4", qdz4),
    TIR_ENTRY("Align.QDZ6", qdz6),
    TIR_ENTRY("Align.QDZ7", qdz7),
    TIR_ENTRY("Align.QDZ8", qdz8),
    TIR_ENTRY("Align.QDZ9", qdz9),
    TIR_ENTRY("Align.QEZ1", qez1),
    TIR_ENTRY("Align.QEZ2", qez2),
    TIR_ENTRY("Align.QEZ3", qez3),
    TIR_ENTRY("Align.QEZ4", qez4),
    TIR_ENTRY("Align.QEZ5", qez5),
    TIR_ENTRY("Align.QHZ1", qhz1),
    TIR_ENTRY("Align.QHZ2", qhz2),
    TIR_ENTRY("Align.QHZ3", qhz3),
    TIR_ENTRY("Align.QHZ4", qhz4),

    /* aligning: combined slip */
    TIR_ENTRY("Align.SSZ1", ssz1),
    TIR_ENTRY("Align.SSZ2", ssz2),
    TIR_ENTRY("Align.SSZ3", ssz3),
    TIR_ENTRY("Align.SSZ4", ssz4),

    /* gyroscopic */
    TIR_ENTRY("Align.QTZ1", qtz1),
    TIR_ENTRY("Align.MBELT", mbelt)
};

#define TIR_TABLE_SIZE (sizeof(tir_table) / sizeof(tir_table[0]))

/* ------------------------------------------------------------------------- */
/* helper functions                                                           */
/* ------------------------------------------------------------------------- */

/* case-insensitive string comparison (portable, no strcasecmp needed) */
static int tir_streq_nocase(const char *a, const char *b)
{
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b))
            return 0;
        a++;
        b++;
    }
    return *a == *b;
}

/* strip spaces/tabs/newlines from both ends (in place) */
static char *tir_trim(char *s)
{
    char *end;
    while (*s && isspace((unsigned char)*s)) s++;
    if (*s == '\0') return s;
    end = s + strlen(s) - 1;
    while (end > s && isspace((unsigned char)*end)) *end-- = '\0';
    return s;
}

/* ------------------------------------------------------------------------- */
/* main function                                                              */
/* ------------------------------------------------------------------------- */

/*
 * reads the .tir file 'filename' and writes the values into 'p'.
 *
 * return value:
 *   >= 0 : number of parameters assigned
 *   -1   : file could not be opened
 *   -2   : invalid arguments (null)
 *
 * all fields are set to 0 beforehand; the scaling factors (l*) are set
 * to 1.0 in case they are missing in the file.
 */
static int read_tir(const char *filename, mf52_param *p)
{
    FILE *fp;
    char  line[512];
    int   assigned = 0;
    size_t i;

    if (filename == NULL || p == NULL)
        return -2;

    fp = fopen(filename, "r");
    if (fp == NULL)
        return -1;

    /* defaults */
    memset(p, 0, sizeof(*p));
    p->lfz0 = p->lcx = p->lmux = p->lex = p->lkx = p->lhx = p->lvx = p->lgax = p->lcy = 1.0;
    p->lmuy = p->ley = p->lky = p->lvy = p->lhy = p->lgay = p->ltr = p->lres = p->lgaz = p->lxal = 1.0;
    p->lyka = p->lvyka = p->ls = p->lsgkp = p->lsgal = p->lgyr = p->lmx = p->lvmx = p->lmy = 1.0;

    while (fgets(line, sizeof(line), fp) != NULL) {
        char *eq, *key, *val, *cmt, *endptr;
        double v;

        /* strip comments: '#' and '$' (both are used in the file) */
        cmt = strpbrk(line, "#$");
        if (cmt) *cmt = '\0';

        /* skip lines without '=' (header, description, blank lines) */
        eq = strchr(line, '=');
        if (eq == NULL)
            continue;
        *eq = '\0';

        key = tir_trim(line);
        val = tir_trim(eq + 1);
        if (*key == '\0' || *val == '\0')
            continue;

        /* value must be numeric, otherwise skip (e.g. strings like "meter") */
        v = strtod(val, &endptr);
        if (endptr == val)
            continue;

        for (i = 0; i < TIR_TABLE_SIZE; i++) {
            if (tir_streq_nocase(key, tir_table[i].key)) {
                *(double *)((char *)p + tir_table[i].offset) = v;
                assigned++;
                break;
            }
        }
    }

    fclose(fp);
    return assigned;
}

#endif /* tir_reader_h */