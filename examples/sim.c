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
    double dt = 0.001; // simulation step time [s]

    /* tire state vector (deformations)
     *   sk[0] = u   longitudinal deformation [m]
     *   sk[1] = nu  lateral deformation      [m]
     */
    double sk[DIM] = {0.0, 0.0};

    /* tire model inputs
     *   w[0] = fz     vertical tire load          [N]
     *   w[1] = vx     longitudinal wheel velocity [m/s]
     *   w[2] = vy     lateral wheel velocity      [m/s]
     *   w[3] = gamma  camber angle                [rad]
     *   w[4] = omega  wheel angular velocity      [rad/s]
     */
    double w[5] = {3000.000, 10.000, 0.000, 0.000, 33.340};

    ode4(deformation_dyn, &time, sk, w, DIM, &dt, &michelin_225_45_R18);

    printf("time = %f s, u = %f m, nu = %f m\n", time, sk[0], sk[1]);
};