#ifndef MF52_H
#define MF52_H

typedef struct{
  double lfz0;
  double lsgkp;
  double lsgal;
  double r0;
  double fz0;
  double cz;
  double breff;
  double dreff;
  double freff;
  double ptx1;
  double ptx2;
  double ptx3;
  double pty1;
  double pty2;
  double pky3;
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
void deformation_dyn(double t, const double s[], double ds[], const double w[], void *param_ptr);
slip_states calc_slipstates (const double s[], const double w[], void *param_ptr);

#endif
