#include <math.h>
#include "mf52.h"

// return the sign of a number
static inline double sign(double num){
  return (num > 0.0) ? 1.0 : ((num < 0.0) ? -1.0 : 0.0);
}

// normalize current tire vertical with nominal pacejka load
static inline double normalize_vertical_load (double fz, const mf52_param *p){
  double fz0_eff = p->fz0 * p->lfz0;
  double dfz = (fz - fz0_eff)/fz0_eff;

  return dfz;
}

// tire relaxation length's
static inline relax_len calc_relax_len (double fz, double dfz, double gamma, const mf52_param *p){
  relax_len rl;

  rl.sigma_k = fz * (p->ptx1 + p->ptx2 * dfz) * exp(-p->ptx3 * dfz) * (p->r0/p->fz0) * p->lsgkp;
  rl.sigma_a = p->pty1 * sin(2 * atan(fz/(p->pty2 * p->fz0 * p->lfz0))) * (1 - p->pky3 * fabs(gamma)) * p->r0 * p->lfz0 * p->lsgal;

  return rl;
}

// ode for tyre deformation, needed for slip
void deformation_dyn (double t, const double s[], double ds[], double w[], void *param_ptr){
  (void)t;
  const mf52_param *p = (const mf52_param *)param_ptr;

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
  double dnu = (rl.sigma_a * vsy - fabs(vx) * nu)/rl.sigma_a;

  ds[0] = du;
  ds[1] = dnu;
}

// transient  slip state calculation
slip_states calc_slipstates (const double s[], const double w[], void *param_ptr) {
  const mf52_param *p = (const mf52_param *)param_ptr;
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

// longitudinal force under pure slip condition
double calc_pure_long_force (const double w[], double kappa, void *param_ptr) {
  const mf52_param *p = (const mf52_param *)param_ptr;

  double fz = w[0];
  double gamma = w[3];
  double gammax = gamma * p->lgax;

  double dfz = normalize_vertical_load(fz, p);

  double svx = fz *(p->pvx1 + p->pvx2 * dfz) * p->lvx * p->lmux;
  double shx = (p->phx1 + p->phx2 * dfz) * p->lhx;
  double kappax = kappa + shx;

  double mux = (p->pdx1 + p->pdx2 * dfz) * (1 - p->pdx3 * pow(gammax,2)) * p->lmux;
  double dx = mux * fz;

  double ex = (p->pex1 + p->pex2 * dfz + p->pex3 * pow(dfz,2)) * (1 - p->pex4 * sign(kappax)) * p->lex;
  if (ex > 1.0){ex = 1.0;}

  double kx = fz * (p->pkx1 + p->pkx2 * dfz) * exp(p->pkx3 * dfz) * p->lkx;
  double cx = p->pcx1 * p->lcx;
  double bx = kx/(cx*dx);

  double fx0 = dx * sin(cx * atan(bx * kappax - ex * (bx * kappax - atan(bx * kappax)))) + svx;

  return fx0;
}

// lateral force under pure slip condition
double calc_pure_lat_force (const double w[], double alpha, void *param_ptr) {
  const mf52_param *p = (const mf52_param *)param_ptr;

  double fz = w[0];
  double gamma = w[3];
  double gammay = gamma * p->lgay;

  double dfz = normalize_vertical_load(fz, p);

  double svy = fz * ((p->pvy1 + p->pvy2 * dfz) * p->lvy + (p->pvy3 + p->pvy4 * dfz) * gammay) * p->lmuy;
  double shy = (p->phy1 + p->phy2 * dfz) * p->lhy + p->phy3 * gammay;
  double alphay = alpha + shy;

  double muy = (p->pdy1 + p->pdy2 * dfz) * (1 - p->pdy3 * pow(gammay,2)) * p->lmuy;
  double dy = muy * fz;

  double ey = (p->pey1 + p->pey2 * dfz) * (1 - (p->pey3 + p->pey4 * gammay) * sign(alphay)) * p->ley;
  if (ey > 1.0){ey = 1.0;}
  
  double ky = p->pky1 * p->fz0 * sin(2 * atan(fz/(p->pky2 * p->fz0 * p->lfz0))) * (1 - p->pky3 * fabs(gammay)) * p->lfz0 * p->lky;
  double cy = p->pcy1 * p->lcy;
  double by = ky/(cy*dy);

  double fy0 = dy * sin(cy * atan(by * alphay - ey * (by * alphay - atan(by * alphay)))) + svy;

  return fy0;
}