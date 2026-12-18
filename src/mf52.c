#include <math.h>
#include "mf52.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------- math helpers ---------- */
// return the sign of a number
static inline double sign(double num){
  return (num < 0.0) ? -1.0 : 1.0;
}

// clamp value inbetween range limits
static inline double clamp(double num, const double min, const double max) {
  return (num < min) ? min : ((num > max) ? max : num);
}

/* ---------- tyre helpers ---------- */
static inline double normalize_vertical_load (double fz, const mf52_param *p){
  double fz0_eff = p->fz0 * p->lfz0;
  double dfz = (fz - fz0_eff)/fz0_eff;

  return dfz;
}

static inline relax_len calc_relax_len (double fz, double dfz, double gamma, const mf52_param *p){
  relax_len rl;

  rl.sigma_k = fz * (p->ptx1 + p->ptx2 * dfz) * exp(-p->ptx3 * dfz) * (p->r0/p->fz0) * p->lsgkp;
  rl.sigma_a = p->pty1 * sin(2 * atan(fz/(p->pty2 * p->fz0 * p->lfz0))) * (1 - p->pky3 * fabs(gamma)) * p->r0 * p->lfz0 * p->lsgal;

  return rl;
}

static inline double  calc_kx (double fz, double dfz, const mf52_param *p){
  return fz * (p->pkx1 + p->pkx2 * dfz) * exp(p->pkx3 * dfz) * p->lkx;
}

static inline double calc_svy (double fz, double dfz, double gammay, const mf52_param *p){
  return fz * ((p->pvy1 + p->pvy2 * dfz) * p->lvy + (p->pvy3 + p->pvy4 * dfz) * gammay) * p->lmuy;
}

static inline double calc_shy (double dfz, double gammay, const mf52_param *p){
  return (p->phy1 + p->phy2 * dfz) * p->lhy + p->phy3 * gammay;
}

static inline double calc_muy (double dfz, double gammay, const mf52_param *p){
  return (p->pdy1 + p->pdy2 * dfz) * (1 - p->pdy3 * pow(gammay,2)) * p->lmuy;
}

static inline double calc_dy (double muy, double fz) {
  return muy * fz;
}

static inline double calc_ky (double fz, double gammay, const mf52_param *p){
  return p->pky1 * p->fz0 * sin(2 * atan(fz/(p->pky2 * p->fz0 * p->lfz0))) * (1 - p->pky3 * fabs(gammay)) * p->lfz0 * p->lky;
}

static inline double calc_cy (const mf52_param *p){
  return p->pcy1 * p->lcy;
}

// dt - pneumatic trail
static inline double calc_dt (double fz, double dfz, double gammaz, const mf52_param *p){
  return fz * (p->qdz1 + p->qdz2 * dfz) * (1 + p->qdz3 * gammaz + p->qdz4 * pow(gammaz,2)) * (p->r0/p->fz0) * p->ltr;
}

// bt - pneumatic trail
static inline double calc_bt (double dfz, double gammaz, const mf52_param *p){
  return (p->qbz1 + p->qbz2 * dfz + p->qbz3 * pow(dfz,2)) * (1 + p->qbz4 * gammaz + p->qbz5 * fabs(gammaz)) * p->lky/p->lmuy;

}

// ct - pnaumatic trail
static inline double calc_ct (const mf52_param *p){
  return p->qcz1;
}

// et - pneumatic trail
static inline double calc_et (double dfz, double gammaz, double bt, double ct, double alphat, const mf52_param *p){
  double et = (p->qez1 + p->qez2 * dfz + p->qez3 * pow(dfz,2)) * (1 + (p->qez4 + p->qez5 * gammaz) * (2/M_PI) * atan(bt * ct * alphat));
  if (et > 1.0) {et = 1.0;}

  return et;
}

/* ---------- transient slip ---------- */
// ode for tyre deformation, needed for slip
void deformation_dyn (double t, const double s[], double ds[], double w[], void *param_ptr){
  (void)t;
  const mf52_param *p = (const mf52_param *)param_ptr;

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double vx = w[1];
  double vy = w[2];
  double gamma = clamp(w[3], p->cammin, p->cammax);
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

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double vx = w[1];
  double gamma = clamp(w[3], p->cammin, p->cammax);

  double u = s[0];
  double nu = s[1];

  const double dfz = normalize_vertical_load(fz, p);
  const relax_len rl = calc_relax_len(fz, dfz, gamma, p);

  sst.long_slip = u/rl.sigma_k * sign(vx);
  sst.slip_angle = atan(nu/rl.sigma_a);

  return sst;
}

/* ---------- pure slip ---------- */
// longitudinal force under pure slip condition -> fx0
double calc_pure_long_force (const double w[], double kappa, void *param_ptr) {
  const mf52_param *p = (const mf52_param *)param_ptr;

  kappa = clamp(kappa, p->kpumin, p->kpumax);

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double gamma = clamp(w[3], p->cammin, p->cammax);
  double gammax = gamma * p->lgax;

  double dfz = normalize_vertical_load(fz, p);

  double svx = fz *(p->pvx1 + p->pvx2 * dfz) * p->lvx * p->lmux;
  double shx = (p->phx1 + p->phx2 * dfz) * p->lhx;
  double kappax = kappa + shx;

  double mux = (p->pdx1 + p->pdx2 * dfz) * (1 - p->pdx3 * pow(gammax,2)) * p->lmux;
  double dx = mux * fz;

  double ex = (p->pex1 + p->pex2 * dfz + p->pex3 * pow(dfz,2)) * (1 - p->pex4 * sign(kappax)) * p->lex;
  if (ex > 1.0){ex = 1.0;}

  double kx = calc_kx(fz, dfz, p);
  double cx = p->pcx1 * p->lcx;
  double bx = kx/(cx*dx);

  return dx * sin(cx * atan(bx * kappax - ex * (bx * kappax - atan(bx * kappax)))) + svx;
}

// lateral force under pure slip condition -> fy0
double calc_pure_lat_force (const double w[], double alpha, void *param_ptr) {
  const mf52_param *p = (const mf52_param *)param_ptr;

  alpha = clamp(alpha, p->alpmin, p->alpmax);

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double gamma = clamp(w[3], p->cammin, p->cammax);
  double gammay = gamma * p->lgay;

  double dfz = normalize_vertical_load(fz, p);

  double svy = calc_svy(fz, dfz, gammay, p);
  double shy = calc_shy(dfz, gammay, p);
  double alphay = alpha + shy;

  double muy = calc_muy(dfz, gammay, p);
  double dy = calc_dy(muy, fz);

  double ey = (p->pey1 + p->pey2 * dfz) * (1 - (p->pey3 + p->pey4 * gammay) * sign(alphay)) * p->ley;
  if (ey > 1.0){ey = 1.0;}
  
  double ky = calc_ky(fz, gammay, p);
  double cy = calc_cy(p);
  double by = ky/(cy*dy);

  return dy * sin(cy * atan(by * alphay - ey * (by * alphay - atan(by * alphay)))) + svy;
}

// aligning torque under pure slip condition -> mz0
double calc_pure_aligning_trq (const double w[], double alpha, double fy0, void *param_ptr) {
  const mf52_param *p = (const mf52_param *)param_ptr;

  alpha = clamp(alpha, p->alpmin, p->alpmax);

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double gamma = clamp(w[3], p->cammin, p->cammax);
  double gammaz = gamma * p->lgaz;
  double gammay = gamma * p->lgay;

  double dfz = normalize_vertical_load(fz, p);

  double shy = calc_shy(dfz, gammay, p);
  double svy = calc_svy(fz, dfz, gammay, p);
  double sht = p->qhz1 + p->qhz2 * dfz + (p->qhz3 + p->qhz4 * dfz) * gammaz;
  double alphat = alpha + sht;

  // helper from pure lat start
  double muy = calc_muy(dfz, gammay, p);
  double dy = calc_dy(muy, fz);
  double ky = calc_ky(fz, gammay, p);
  double cy = calc_cy(p);
  double by = ky/(cy*dy);
  // helper from pure lat end

  // pneumatic trail
  double dt = calc_dt(fz, dfz, gammaz, p);
  double bt = calc_bt(dfz, gammaz, p);
  double ct = calc_ct(p);
  double et = calc_et(dfz, gammaz, bt, ct, alphat, p);
  double t =  dt * cos(ct * atan(bt * alphat - et * (bt * alphat - atan(bt * alphat))))*cos(alpha);

  // residual torque
  double shr = shy + svy/ky;
  double alphar = alpha + shr;

  double dr = fz * ((p->qdz6 + p->qdz7 * dfz) * p->lres + (p->qdz8 + p->qdz9 * dfz) * gammaz) * p->r0 * p->lmuy;
  double br = p->qbz9 * p->lky/p->lmuy + p->qbz10 * by * cy;
  double mzr = dr * cos(atan(br * alphar)) * cos(alpha);

  // aligning torque
  return -t * fy0 + mzr;
}

/* ---------- combined slip ---------- */
// longitudinal force under combined slip condition -> fx
double calc_combined_long_force (const double w[], double fx0, slip_states sst, void *param_ptr){
  const mf52_param *p = (const mf52_param *)param_ptr;

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double kappa = clamp(sst.long_slip, p->kpumin, p->kpumax);
  double alpha = clamp(sst.slip_angle, p->alpmin, p->alpmax);

  double dfz = normalize_vertical_load(fz, p);

  double shxal = p->rhx1;
  double alphas = alpha + shxal;

  double bxal = p->rbx1 * cos(atan(p->rbx2 * kappa)) * p->lxal;
  double cxal = p->rcx1;
  double exal = p->rex1 + p->rex2 * dfz;

  double gxal = cos(cxal * atan(bxal * alphas - exal * (bxal * alphas - atan(bxal * alphas))))
              / cos(cxal * atan(bxal * shxal - exal * (bxal * shxal - atan(bxal * shxal))));

  return fx0 * gxal;
}

// lateral force under combined slip condition -> fy
double calc_combined_lat_force (const double w[], double fy0, slip_states sst, void *param_ptr){
  const mf52_param *p = (const mf52_param *)param_ptr;

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double gamma = clamp(w[3], p->cammin, p->cammax);
  double gammay = gamma * p->lgay;

  double kappa = clamp(sst.long_slip, p->kpumin, p->kpumax);
  double alpha = clamp(sst.slip_angle, p->alpmin, p->alpmax);

  double dfz = normalize_vertical_load(fz, p);

  double shykp = p->rhy1 + p->rhy2 * dfz;
  double kappas = kappa + shykp;

  double bykp = p->rby1 * cos(atan(p->rby2 * (alpha - p->rby3))) * p->lyka;
  double cykp = p->rcy1;
  double eykp = p->rey1 + p->rey2 * dfz;

  double muy = calc_muy(dfz, gammay, p);
  double dvykp = muy * fz * (p->rvy1 + p->rvy2 * dfz + p->rvy3 * gamma) * cos(atan(p->rvy4 * alpha));
  double svykp = dvykp * sin(p->rvy5 * atan(p->rvy6 * kappa)) * p->lvyka;

  double gykp = cos(cykp * atan(bykp * kappas - eykp * (bykp * kappas - atan(bykp * kappas))))
              / cos(cykp * atan(bykp * shykp - eykp * (bykp * shykp - atan(bykp * shykp))));

  return fy0 * gykp + svykp;
}

// mzprime
double calc_combined_aligning_trq (const double w[], slip_states sst, double fx, double fy, void *param_ptr){
  const mf52_param *p = (const mf52_param *)param_ptr;

  double kappa = clamp(sst.long_slip, p->kpumin, p->kpumax);
  double alpha = clamp(sst.slip_angle, p->alpmin, p->alpmax);

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double dfz = normalize_vertical_load(fz, p);

  double gamma = clamp(w[3], p->cammin, p->cammax);
  double gammaz = gamma * p->lgaz;
  double gammay = gamma * p->lgay;

  double kx = calc_kx(fz, dfz, p);
  double ky = calc_ky(fz, gammay, p);

  double sht = p->qhz1 + p->qhz2 * dfz + (p->qhz3 + p->qhz4 * dfz) * gammaz;
  double alphat = alpha + sht;

  // pneumatic trail
  double dt = calc_dt(fz, dfz, gammaz, p);
  double bt = calc_bt(dfz, gammaz, p);
  double ct = calc_ct(p);
  double et = calc_et(dfz, gammaz, bt, ct, alphat, p);

  double alphateq = atan(sqrt(pow(tan(alphat),2)+ pow((kx/ky),2) * pow(kappa,2))) * sign(alphat);

  // residual
  double shy = calc_shy(dfz, gammay, p);
  double svy = calc_svy(fz, dfz, gammay, p);
  double shr = shy + svy/ky;
  double alphar = alpha + shr;

  double alphareq = atan(sqrt(pow(tan(alphar),2)+ pow((kx/ky),2) * pow(kappa,2))) * sign(alphar);

  double t = dt * cos(ct * atan(bt * alphateq - et * (bt * alphateq - atan(bt * alphateq)))) * cos(alpha);

  double muy = calc_muy(dfz, gammay, p);
  double dvykp = muy * fz * (p->rvy1 + p->rvy2 * dfz + p->rvy3 * gamma) * cos(atan(p->rvy4 * alpha));
  double svykp = dvykp * sin(p->rvy5 * atan(p->rvy6 * kappa)) * p->lvyka;
  double fyprime = fy - svykp;

  double s = (p->ssz1 + p->ssz2 * (fy/p->fz0) + (p->ssz3 + p->ssz4 * dfz) * gamma) * p->r0 * p->ls;

  double dy = calc_dy(muy, fz);
  double cy = calc_cy(p);
  double by = ky/(cy*dy);
  double dr = fz * ((p->qdz6 + p->qdz7 * dfz) * p->lres + (p->qdz8 + p->qdz9 * dfz) * gammaz) * p->r0 * p->lmuy;
  double br = p->qbz9 * p->lky/p->lmuy + p->qbz10 * by * cy;
  double mzr = dr * cos(atan(br * alphareq)) * cos(alpha);

  return -t * fyprime + mzr + s * fx;
}

// mx - use fy0 for pure slip, fy for combined slip
double calc_overturning_moment (const double w[], double fy, void *param_ptr){
  const mf52_param *p = (const mf52_param *)param_ptr;

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double gamma = clamp(w[3], p->cammin, p->cammax);

  return p->r0 * fz * (p->qsx1 * p->lvmx + (-p->qsx2 * gamma + p->qsx3 * fy/p->fz0) * p->lmx);
}

// my
double calc_rolling_resistance (const double w[], double fx, void *param_ptr){
  const mf52_param *p = (const mf52_param *)param_ptr;

  double fz = clamp(w[0], p->fzmin, p->fzmax);
  double vx = w[1];
  double vref = p->longvl;

  if (p->qsy1 == 0.0 && p->qsy2 == 0.0) {
    double dfz = normalize_vertical_load(fz, p);
    double svx = fz * (p->pvx1 + p->pvx2 * dfz) * p->lvx * p->lmux;
    double shx = (p->phx1 + p->phx2 * dfz) * p->lhx;
    double kx = calc_kx(fz, dfz, p);

    return p->r0 * (svx + kx * shx);
  }

  return p->r0 * fz * (p->qsy1 + p->qsy2 * fx/p->fz0 + p->qsy3 * fabs(vx/vref) + p->qsy4 * pow(vx/vref,4));
}


// mz gyroscopic couple to be done
// double calc_gyroscopic_couple(){
//  return cgyr * p->mbelt
//}

/* ---------- complete tire ---------- */
// all forces and torques under combined slip condition for one tire
tire_output calc_tire (const double w[], slip_states sst, void *param_ptr){
  tire_output out;

  double fx0 = calc_pure_long_force(w, sst.long_slip, param_ptr);
  double fy0 = calc_pure_lat_force(w, sst.slip_angle, param_ptr);

  out.fx = calc_combined_long_force(w, fx0, sst, param_ptr);
  out.fy = calc_combined_lat_force(w, fy0, sst, param_ptr);

  out.mx = calc_overturning_moment(w, out.fy, param_ptr);
  out.my = calc_rolling_resistance(w, out.fx, param_ptr);
  out.mz = calc_combined_aligning_trq(w, sst, out.fx, out.fy, param_ptr);

  return out;
}