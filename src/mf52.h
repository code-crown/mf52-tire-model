#ifndef MF52_H
#define MF52_H

typedef struct{
  // model
  double longvl;

  // dimension
  double r0;

  // range limits
  double kpumin, kpumax, alpmin, alpmax;                             
  double cammin, cammax, fzmin, fzmax;

  // vertical coeff
  double cz, breff, dreff, freff, fz0;

  // relaxattion coeff
  double ptx1, ptx2, ptx3, pty1, pty2;

  // long coeff pure slip 
  double pcx1, pdx1, pdx2, pdx3, pex1, pex2, pex3, pex4;
  double pkx1, pkx2, pkx3, phx1, phx2, pvx1, pvx2;

  // long coeff combined slip
  double rbx1, rbx2, rcx1, rex1, rex2, rhx1;

  // lat coeff pure slip
  double pcy1, pdy1, pdy2, pdy3, pey1, pey2, pey3, pey4;
  double pky1, pky2, pky3, phy1, phy2, phy3, pvy1, pvy2, pvy3, pvy4;

  // lat coeff combined slip
  double rby1, rby2, rby3, rcy1, rey1, rey2, rhy1, rhy2;
  double rvy1, rvy2, rvy3, rvy4, rvy5, rvy6; 

  // overturning coeff
  double qsx1, qsx2, qsx3;

  // rolling coeff
  double qsy1, qsy2, qsy3, qsy4;

  // aligning coeff pure slip
  double qbz1, qbz2, qbz3, qbz4, qbz5, qbz9, qbz10, qcz1;
  double qdz1, qdz2, qdz3, qdz4, qdz6, qdz7, qdz8, qdz9;
  double qez1, qez2, qez3, qez4, qez5, qhz1, qhz2, qhz3, qhz4;

  // aligning coeff combined slip
  double ssz1, ssz2, ssz3, ssz4;

  // gyroscopic coeff
  double mbelt, qtz1;

  // scaling
  double lfz0, lcx, lmux, lex, lkx, lhx, lvx, lgax, lcy;
  double lmuy, ley, lky, lvy, lhy, lgay, ltr, lres, lgaz, lxal;
  double lyka, lvyka, ls, lsgkp, lsgal, lgyr, lmx, lvmx, lmy;
} mf52_param;

typedef struct{
  double sigma_k; 
  double sigma_a;
} relax_len;

typedef struct{
  double long_slip;
  double slip_angle;
} slip_states;

// result of calc_tire
typedef struct{
  double fx, fy;      // forces [N]
  double mx, my, mz;  // torques [Nm]
} tire_output;

// functions for calculation of long slip and slip angle for just one tire
void deformation_dyn(double t, const double s[], double ds[], double w[], void *param_ptr);
slip_states calc_slipstates (const double s[], const double w[], void *param_ptr);

// functions for calculation of steady state 
// longitudinal and lateral tire forces and aligning torque 
// under pure slip condition
double calc_pure_long_force (const double w[], double kappa, void *param_ptr);
double calc_pure_lat_force (const double w[], double alpha, void *param_ptr);
double calc_pure_aligning_trq (const double w[], double alpha, double fy0, void *param_ptr);

// longitudinal and lateral tire forces and aligning torque 
// under combined slip condition
double calc_combined_long_force (const double w[], double fx0, slip_states sst, void *param_ptr);
double calc_combined_lat_force (const double w[], double fy0, slip_states sst, void *param_ptr);
double calc_combined_aligning_trq (const double w[], slip_states sst, double fx, double fy, void *param_ptr);

// mx - use fy0 for pure slip, fy for combined slip
double calc_overturning_moment (const double w[], double fy, void *param_ptr);
double calc_rolling_resistance (const double w[], double fx, void *param_ptr);

// all in one: fx, fy, mx, my and mz under combined slip condition
// for just one tire, the functions above can still be called individually
tire_output calc_tire (const double w[], slip_states sst, void *param_ptr);

#endif