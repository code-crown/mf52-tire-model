#ifndef MF52_H
#define MF52_H

typedef struct{
    double r0;                                                    // dimension
    double cz, breff, dreff, freff, fz0;                          // vertical
    double ptx1, ptx2, ptx3, pty1, pty2, pky3;                    // relaxattion
    double pcx1, pdx1, pdx2, pdx3, pex1, pex2, pex3, pex4;        // long coeff pure slip
    double pkx1, pkx2, pkx3, phx1, phx2, pvx1, pvx2;              // long coeff pure slip
    double lfz0, lcx, lmux, lex, lkx, lhx, lvx, lgax, lcy;        // scaling
    double lmuy, ley, lky, lvy, lhy, lgay, ltr, lres, lgaz, lxal; // scaling
    double lyka, lvyka, ls, lsgkp, lsgal, lgyr, lmx, lvmx, lmy;   // scaling
} param;

typedef struct{
  double sigma_k; 
  double sigma_a;
} relax_len;

typedef struct{
  double long_slip;
  double slip_angle;
} slip_states;

// functions for calculation of long slip and slip angle for just one tire
void deformation_dyn(double t, const double s[], double ds[], double w[], void *param_ptr);
slip_states calc_slipstates (const double s[], const double w[], void *param_ptr);

double calc_pure_long_force (const double w[], double kappa, void *param_ptr);

#endif
