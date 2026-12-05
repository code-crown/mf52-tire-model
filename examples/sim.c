/* slip.c - minimal tire simulation example
 *
 * integrates the tire deformation states of all four wheels for one time step
 * (ode4) and computes the resulting slip states (long. slip, slip angle)
 * with the mf52 tire model and the michelin 225/45 r18 parameter set.
 *
 * wheel suffixes: fl = front left, fr = front right,
 *                 rl = rear left,  rr = rear right
 */

#include "mf52.h"
#include "odeslv.h"
#include <stdio.h>

#define DIM 2 // dimension of the state vector

struct parameters {
    double r0;                                  // dimension
    double cz, breff, dreff, freff, fz0;        // vertical
    double ptx1, ptx2, ptx3, pty1, pty2, pky3;  // relaxattion
    double lfz0, lsgkp, lsgal;                  // scaling
} michelin_225_45_R18;

int main(void){
    michelin_225_45_R18.r0 = 0.330;
    michelin_225_45_R18.cz = 304966.37581778795;
    michelin_225_45_R18.breff = 2.949240741214477;
    michelin_225_45_R18.dreff = 0.25033545656908374;
    michelin_225_45_R18.freff = 0.050897363409213935;
    michelin_225_45_R18.fz0 = 5350.0;
    michelin_225_45_R18.ptx1 = 2.0;
    michelin_225_45_R18.ptx2 = 1.5;
    michelin_225_45_R18.ptx3 = 0.5;
    michelin_225_45_R18.pty1 = 2.2451013337777623;
    michelin_225_45_R18.pty2 = 2.603941009433115;
    michelin_225_45_R18.pky3 = 0.10901953462112798;
    michelin_225_45_R18.lfz0 = 1;
    michelin_225_45_R18.lsgkp = 1;
    michelin_225_45_R18.lsgal = 1;

    double time = 0; // sim start time [s]
    double time_stop = 5; // sim stop time [s]
    double dt = 0.001; // simulation step time [s]
    double t; // local copy of the sim time, advanced by ode solver
    long n_steps = (long)(time_stop / dt + 0.5);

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
    double w_fl[5] = {3000.000, 10.000, 0.100, 0.000, 40.340};
    double w_fr[5] = {3000.000, 10.000, 0.100, 0.000, 40.340};
    double w_rl[5] = {3000.000, 10.000, 0.100, 0.000, 40.340};
    double w_rr[5] = {3000.000, 10.000, 0.100, 0.000, 40.340};

    slip_states sst_fl;
    slip_states sst_fr;
    slip_states sst_rl;
    slip_states sst_rr;

    // simulation
     for (long i = 0; i < n_steps; i++) {
        // every wheel starts from the same time, time itself advances once per step, just a "fix" for the used solver
        t = time; ode4(deformation_dyn, &t, sk_fl, w_fl, DIM, &dt, &michelin_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_fr, w_fr, DIM, &dt, &michelin_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_rl, w_rl, DIM, &dt, &michelin_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_rr, w_rr, DIM, &dt, &michelin_225_45_R18);
        time += dt;

        sst_fl = calc_slipstates (sk_fl, w_fl, &michelin_225_45_R18);
        sst_fr = calc_slipstates (sk_fr, w_fr, &michelin_225_45_R18);
        sst_rl = calc_slipstates (sk_rl, w_rl, &michelin_225_45_R18);
        sst_rr = calc_slipstates (sk_rr, w_rr, &michelin_225_45_R18);

        printf("%.4f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n", time,
            sst_fl.long_slip, sst_fl.slip_angle,
            sst_fr.long_slip, sst_fr.slip_angle,
            sst_rl.long_slip, sst_rl.slip_angle,
            sst_rr.long_slip, sst_rr.slip_angle);

    }

    return 0;
}