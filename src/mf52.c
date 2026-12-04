#include <math.h>
#include "mf52.h"

// return the sign of a number
static inline double sign(double num){
  return (num > 0.0) ? 1.0 : ((num < 0.0) ? -1.0 : 0.0);
}

// normalize current tire vertical with nominal pacejka load
static inline double normalize_vertical_load (double fz, const param *p){
  double fz0_eff = p->fz0 * p->lfz0;
  double dfz = (fz - fz0_eff)/fz0_eff;

  return dfz;
}

// tire relaxation length's
static inline relax_len calc_relax_len (double fz, double dfz, double gamma, const param *p){
  relax_len rl;

  rl.sigma_k = fz * (p->ptx1 + p->ptx2 * dfz) * exp(-p->ptx3 * dfz) * (p->r0/p->fz0) * p->lsgkp;
  rl.sigma_a = p->pty1 * sin(2 * atan(fz/(p->pty2 * p->fz0 * p->lfz0))) * (1 - p->pky3 * fabs(gamma)) * p->r0 * p->lfz0 * p->lsgal;

  return rl;
}

// ode for tyre deformation, needed for slip
void deformation_dyn (double t, const double s[], double ds[], const double w[], void *param_ptr){
  (void)t;
  const param *p = (const param *)param_ptr;

  double fz = w[0];
  double vx = w[1];
  double vy = w[2];
  double gamma = w[3];
  double omega = w[4];

  double u = s[0];
  double nu = s[1];

  double r = fz/p->cz;
  double rfz0 = p->fz0/p->cz;
  double rd = r/rfz0;
  double re = p->r0 - rfz0 * (p->dreff * atan(p->breff * rd) + p->freff * rd); 

  double vsx = vx - omega * re;
  double vsy = vy;

  const double dfz = normalize_vertical_load(fz, p);
  const relax_len rl = calc_relax_len(fz, dfz, gamma, p);

  double du = (-rl.sigma_k * vsx - fabs(vx) * u)/rl.sigma_k;
  double dnu = (-rl.sigma_a * vsy - fabs(vx) * nu)/rl.sigma_a;

  ds[0] = du;
  ds[1] = dnu;
}

// transient  slip state calculation
slip_states calc_slipstates (const double s[], const double w[], void *param_ptr) {
  const param *p = (const param *)param_ptr;
  slip_states sst;

  double fz = w[0];
  double vx = w[1];
  double gamma = w[3];

  double u = s[0];
  double nu = s[1];

  const double dfz = normalize_vertical_load(fz, p);
  const relax_len rl = calc_relax_len(fz, dfz, gamma, p);

  sst.long_slip = u/rl.sigma_k * sign(vx);
  sst.slip_angle = atan(nu/rl.sigma_a);

  return sst;
}
