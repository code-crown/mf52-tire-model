#ifndef MF52_H
#define MF52_H

typedef struct{
    double r0;                                                          // dimension
    double cz, breff, dreff, freff, fz0;                                // vertical
    double ptx1, ptx2, ptx3, pty1, pty2;                                // relaxattion
    double pcx1, pdx1, pdx2, pdx3, pex1, pex2, pex3, pex4;              // long coeff pure slip
    double pkx1, pkx2, pkx3, phx1, phx2, pvx1, pvx2;                    // long coeff pure slip
    double pcy1, pdy1, pdy2, pdy3, pey1, pey2, pey3, pey4;              // lat coeff pure slip
    double pky1, pky2, pky3, phy1, phy2, phy3, pvy1, pvy2, pvy3, pvy4;  // lat coeff pure slip
    double lfz0, lcx, lmux, lex, lkx, lhx, lvx, lgax, lcy;              // scaling
    double lmuy, ley, lky, lvy, lhy, lgay, ltr, lres, lgaz, lxal;       // scaling
    double lyka, lvyka, ls, lsgkp, lsgal, lgyr, lmx, lvmx, lmy;         // scaling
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

// functions for calculation of steady state 
// longitudinal and lateral tire forces under pure slip condition
double calc_pure_long_force (const double w[], double kappa, void *param_ptr);
double calc_pure_lat_force (const double w[], double alpha, void *param_ptr);

#endif
