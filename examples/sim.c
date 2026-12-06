/* slip.c - minimal tire simulation example
 *
 * integrates the tire deformation states of all four wheels for one time step
 * (ode4) and computes the resulting slip states (long. slip, slip angle)
 * with the mf52 tire model and the michelin 225/45 r18 parameter set.
 *
 * wheel suffixes: fl = front left, fr = front right,
 *                 rl = rear left,  rr = rear right
 */

#include "csvio.h"
#include <math.h>
#include "mf52.h"
#include "odeslv.h"
#include <stdio.h>

#define DIM 2 // dimension of the state vector

// tire parameter struct
struct param {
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
} michelin_225_45_R18;

// measurement data storrage array
static double data[CSV_MAXROWS][CSV_NCOLS];

// prototype of helper function to turn measurement data into something that the tire model can work with
void calc_wheel_velocities(double w_fl[], double w_fr[], double w_rl[], double w_rr[], double veh_states[]);

int main(void){
    // dimension
    michelin_225_45_R18.r0 = 0.330;

    // vertical
    michelin_225_45_R18.cz = 304966.37581778795;
    michelin_225_45_R18.breff = 2.949240741214477;
    michelin_225_45_R18.dreff = 0.25033545656908374;
    michelin_225_45_R18.freff = 0.050897363409213935;
    michelin_225_45_R18.fz0 = 5350.0;

    // longitudinal pure slip
    michelin_225_45_R18.pcx1 = 2.143313845418606;
    michelin_225_45_R18.pdx1 = 1.14291003339332;
    michelin_225_45_R18.pdx2 = -0.24068942402366925;
    michelin_225_45_R18.pdx3 = 6.742800194059042;
    michelin_225_45_R18.pex1 = 1.000944107909699;
    michelin_225_45_R18.pex2 = 0.1278263448839675;
    michelin_225_45_R18.pex3 = -0.009881102801975761;
    michelin_225_45_R18.pex4 = -0.07349272315407433;
    michelin_225_45_R18.pkx1 = 29.641020264691814;
    michelin_225_45_R18.pkx2 = 16.89110347166699;
    michelin_225_45_R18.pkx3 = -0.3051256979129581;
    michelin_225_45_R18.phx1 = 0.002267140511586051;
    michelin_225_45_R18.phx2 = -6.896257736960683e-05;
    michelin_225_45_R18.pvx1 = -0.0461905674844877;
    michelin_225_45_R18.pvx2 = 0.011795851610972503;

    // lateral pure slip
    michelin_225_45_R18.pcy1 = 1.5044781496995638;
    michelin_225_45_R18.pdy1 = 1.1521195436630227;
    michelin_225_45_R18.pdy2 = -0.23954480250570506;
    michelin_225_45_R18.pdy3 = 2.7301245308154916;
    michelin_225_45_R18.pey1 = -0.8140995242729544;
    michelin_225_45_R18.pey2 = -0.6941856734144136;
    michelin_225_45_R18.pey3 = 0.2995506478637083;
    michelin_225_45_R18.pey4 = -5.407942246884945;
    michelin_225_45_R18.pky1 = -25.376280505938563;
    michelin_225_45_R18.pky2 = 2.0604900161557698;
    michelin_225_45_R18.pky3 = 0.10901953462112798;
    michelin_225_45_R18.phy1 = 0.001410842941067892;
    michelin_225_45_R18.phy2 = 0.0010199649140585868;
    michelin_225_45_R18.phy3 = 0.011386784521580224;
    michelin_225_45_R18.pvy1 = 0.020211536306147946;
    michelin_225_45_R18.pvy2 = -0.0028301651151758163;
    michelin_225_45_R18.pvy3 = -0.8020766778076666;
    michelin_225_45_R18.pvy4 = -0.246480171089489;
    michelin_225_45_R18.pky3 = 0.10901953462112798;

    // relaxation length
    michelin_225_45_R18.ptx1 = 2.0;
    michelin_225_45_R18.ptx2 = 1.5;
    michelin_225_45_R18.ptx3 = 0.5;
    michelin_225_45_R18.pty1 = 2.2451013337777623;
    michelin_225_45_R18.pty2 = 2.603941009433115;

    // scaling coefficients
    michelin_225_45_R18.lfz0 = 1;
    michelin_225_45_R18.lcx = 1;
    michelin_225_45_R18.lmux = 1;
    michelin_225_45_R18.lex = 1;
    michelin_225_45_R18.lkx = 1;
    michelin_225_45_R18.lhx = 1;
    michelin_225_45_R18.lvx = 1;
    michelin_225_45_R18.lgax = 1;
    michelin_225_45_R18.lcy = 1;
    michelin_225_45_R18.lmuy = 1;
    michelin_225_45_R18.ley = 1;
    michelin_225_45_R18.lky = 1;
    michelin_225_45_R18.lhy = 1;
    michelin_225_45_R18.lvy = 1;
    michelin_225_45_R18.lgay = 1;
    michelin_225_45_R18.ltr = 1;
    michelin_225_45_R18.lres = 1;
    michelin_225_45_R18.lgaz = 1;
    michelin_225_45_R18.lxal = 1;
    michelin_225_45_R18.lyka = 1;
    michelin_225_45_R18.ls = 1;
    michelin_225_45_R18.lsgkp = 1;
    michelin_225_45_R18.lsgal = 1;
    michelin_225_45_R18.lgyr = 1;
    michelin_225_45_R18.lmx = 1;
    michelin_225_45_R18.lvmx = 1;
    michelin_225_45_R18.lmy = 1;

    // rad in measuremnet data
    long n = read_csv("examples/sys_lane_change_vda_passive_00-52_59.csv",
                      data, CSV_MAXROWS);
    if (n < 0) return 1;

    double time = 0; // sim start time [s]
    //double time_stop = 5; // sim stop time [s]
    double dt = 0.001; // simulation step time [s]
    double t; // local copy of the sim time, advanced by ode solver
    long n_steps = n - 2; // skip the all-zero last row

    /* tire state vector (deformations)
     *   sk[0] = u   longitudinal deformation [m]
     *   sk[1] = nu  lateral deformation      [m]
     */
    double sk_fl[DIM] = {0.0, 0.0};
    double sk_fr[DIM] = {0.0, 0.0};
    double sk_rl[DIM] = {0.0, 0.0};
    double sk_rr[DIM] = {0.0, 0.0}; 

    /* tire model inputs, can come from measurements or game engine
     *   w[0] = fz     vertical tire load          [N]
     *   w[1] = vx     longitudinal wheel velocity [m/s]
     *   w[2] = vy     lateral wheel velocity      [m/s]
     *   w[3] = gamma  camber angle                [rad]
     *   w[4] = omega  wheel angular velocity      [rad/s]
     */
    double w_fl[5] = {3000.000, 10.000, 0.000, 0.000, 40.340};
    double w_fr[5] = {3000.000, 10.000, 0.000, 0.000, 40.340};
    double w_rl[5] = {3000.000, 10.000, 0.000, 0.000, 40.340};
    double w_rr[5] = {3000.000, 10.000, 0.000, 0.000, 40.340};

    slip_states sst_fl;
    slip_states sst_fr;
    slip_states sst_rl;
    slip_states sst_rr;

    // prepare output file
    FILE *f = fopen("examples/out/output.csv", "w");
    if (f == NULL) { perror("examples/out/output.csv"); return 1; }

    fprintf(f, "time,"
           "kappa_fl,alpha_fl,kappa_fr,alpha_fr,kappa_rl,alpha_rl,kappa_rr,alpha_rr,"
           "fx_fl,fy_fl,fx_fr,fy_fr,fx_rl,fy_rl,fx_rr,fy_rr\n");

    // simulation
    for (long i = 0; i <= n_steps; i++) {
        double veh[4] = { data[i][REF_YAW_RATE], data[i][REF_BETA], data[i][REF_V], data[i][STEERING_WHEEL_ANGLE] };

        // get nessessary inputs from measurement data
        calc_wheel_velocities(w_fl, w_fr, w_rl, w_rr, veh);
        w_fl[3] = -data[i][REF_CAMBER_FL];  w_fr[3] = data[i][REF_CAMBER_FR];
        w_rl[3] = -data[i][REF_CAMBER_RL];  w_rr[3] = data[i][REF_CAMBER_RR];
        w_fl[4] = w_fl[1] / 0.325;  w_fr[4] = w_fr[1] / 0.325;
        w_rl[4] = w_rl[1] / 0.325;  w_rr[4] = w_rr[1] / 0.325;

        sst_fl = calc_slipstates (sk_fl, w_fl, &michelin_225_45_R18);
        sst_fr = calc_slipstates (sk_fr, w_fr, &michelin_225_45_R18);
        sst_rl = calc_slipstates (sk_rl, w_rl, &michelin_225_45_R18);
        sst_rr = calc_slipstates (sk_rr, w_rr, &michelin_225_45_R18);

        double fx0_fl = calc_pure_long_force(w_fl, sst_fl.long_slip, &michelin_225_45_R18);
        double fx0_fr = calc_pure_long_force(w_fr, sst_fr.long_slip, &michelin_225_45_R18);
        double fx0_rl = calc_pure_long_force(w_rl, sst_rl.long_slip, &michelin_225_45_R18);
        double fx0_rr = calc_pure_long_force(w_rr, sst_rr.long_slip, &michelin_225_45_R18);

        double fy0_fl = calc_pure_lat_force(w_fl, sst_fl.slip_angle, &michelin_225_45_R18);
        double fy0_fr = calc_pure_lat_force(w_fr, sst_fr.slip_angle, &michelin_225_45_R18);
        double fy0_rl = calc_pure_lat_force(w_rl, sst_rl.slip_angle, &michelin_225_45_R18);
        double fy0_rr = calc_pure_lat_force(w_rr, sst_rr.slip_angle, &michelin_225_45_R18);

        fprintf(f, "%.4f,"
           "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
           "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
            time,
            sst_fl.long_slip, sst_fl.slip_angle,
            sst_fr.long_slip, sst_fr.slip_angle,
            sst_rl.long_slip, sst_rl.slip_angle,
            sst_rr.long_slip, sst_rr.slip_angle,
            fx0_fl, fy0_fl, fx0_fr, fy0_fr,
            fx0_rl, fy0_rl, fx0_rr, fy0_rr);

         if (i == n_steps) break;

        // every wheel starts from the same time, time itself advances once per step, just a "fix" for the used solver
        t = time; ode4(deformation_dyn, &t, sk_fl, w_fl, DIM, &dt, &michelin_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_fr, w_fr, DIM, &dt, &michelin_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_rl, w_rl, DIM, &dt, &michelin_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_rr, w_rr, DIM, &dt, &michelin_225_45_R18);
        time += dt;

    }

    fclose(f);
    return 0;
}

void calc_wheel_velocities(double w_fl[], double w_fr[], double w_rl[], double w_rr[], double veh_states[]) {
    double dpsi = veh_states[0]; // yaw rate [rad/s]
    double beta = veh_states[1]; // sideslip angle [rad]
    double v = veh_states[2]; // vehicle cog velocity [m/s] - cog = center of gravity
    double delta = veh_states[3]; // steering wheel angle

    double delta_fl = delta / 13.000;
    double delta_fr = delta / 13.000;
    double delta_rl = 0.000;
    double delta_rr = 0.000;
    
    // vehicle geometric parameter
    const double sv = 1.578; // track width front [m]
    const double sh = 1.550; // track width rear [m]
    const double lv = 0.970; // distance front axle to cog[m] - cog = center of gravity
    const double lh = 1.567; // distance rear axle to cog[m] - cog = center of gravity

    double vx_fl = v * cos(beta) + dpsi * (-sv/2);
    double vy_fl = v * sin(beta) + dpsi * (lv);

    double vx_fr = v * cos(beta) + dpsi * (sv/2);
    double vy_fr = v * sin(beta) + dpsi * (lv);

    double vx_rl = v * cos(beta) + dpsi * (-sh/2);
    double vy_rl = v * sin(beta) + dpsi * (-lh);

    double vx_rr = v * cos(beta) + dpsi * (sh/2);
    double vy_rr = v * sin(beta) + dpsi * (-lh);

    w_fl[1] = vx_fl * cos(delta_fl) + vy_fl * sin(delta_fl);
    w_fl[2] = -vx_fl * sin(delta_fl) + vy_fl * cos(delta_fl);
    
    w_fr[1] = vx_fr * cos(delta_fr) + vy_fr * sin(delta_fr);
    w_fr[2] = -vx_fr * sin(delta_fr) + vy_fr * cos(delta_fr);

    w_rl[1] = vx_rl * cos(delta_rl) + vy_rl * sin(delta_rl);
    w_rl[2] = -vx_rl * sin(delta_rl) + vy_rl * cos(delta_rl);

    w_rr[1] = vx_rr * cos(delta_rr) + vy_rr * sin(delta_rr);
    w_rr[2] = -vx_rr * sin(delta_rr) + vy_rr * cos(delta_rr);
}