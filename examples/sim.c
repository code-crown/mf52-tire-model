/* slip.c - minimal tire simulation example
 *
 * integrates the tire deformation states of all four wheels for one time step
 * (ode4) and computes the resulting slip states (long. slip, slip angle)
 * with the mf52 tire model and a generic 225/45 r18 parameter set.
 *
 * wheel suffixes: fl = front left, fr = front right,
 *                 rl = rear left,  rr = rear right
 */

#include "include/csvio.h"
#include <math.h>
#include "mf52.h"
#include "odeslv.h"
#include <stdio.h>
#include "tirreader.h"

#define DIM 2 // dimension of the state vector
#define N_WHEELS 4 // fl, fr, rl, rr

// paths to needed files
const char *tir_path = "examples/tires/MF52_22545R18.tir";
const char *csv_path = "examples/measurements/sys_lane_change_vda_passive_00-52_59.csv";

// measurement data storrage array
static double data[CSV_MAXROWS][CSV_NCOLS];

// prototype of helper function to turn measurement data into something that the tire model can work with
void calc_wheel_velocities(double w_fl[], double w_fr[], double w_rl[], double w_rr[], double veh_states[]);

int main(void){
    // load tire parameter
    mf52_param MF52_225_45_R18;
    int k = read_tir(tir_path, &MF52_225_45_R18);
    if (k< 0) { fprintf(stderr, "tir_read failed (code %d)\n", k); return 1;}

    // rad in measuremnet data
    long n = read_csv(csv_path, data, CSV_MAXROWS);
    if (n < 0) return 1;

    double time = 0; // sim start time [s]
    //double time_stop = 5; // sim stop time [s]
    double dt = 0.001; // simulation step time [s]
    double t; // local copy of the sim time, advanced by ode solver
    long n_steps = n - 2; // skip the all-zero last row

    /* wheel order in all arrays: fl, fr, rl, rr
     *
     * tire state vector (deformations)
     *   sk[k][0] = u   longitudinal deformation [m]
     *   sk[k][1] = nu  lateral deformation      [m]
     */
    double sk[N_WHEELS][DIM] = {{0.0}};

    /* tire model inputs, can come from measurements or game engine
     *   w[k][0] = fz     vertical tire load          [N]
     *   w[k][1] = vx     longitudinal wheel velocity [m/s]
     *   w[k][2] = vy     lateral wheel velocity      [m/s]
     *   w[k][3] = gamma  camber angle                [rad]
     *   w[k][4] = omega  wheel angular velocity      [rad/s]
     */
    double w[N_WHEELS][5] = {
        {3000.000, 10.000, 0.000, 0.000, 40.340},
        {3000.000, 10.000, 0.000, 0.000, 40.340},
        {3000.000, 10.000, 0.000, 0.000, 40.340},
        {3000.000, 10.000, 0.000, 0.000, 40.340}
    };

    const double camber_sign[N_WHEELS] = {-1.0, 1.0, -1.0, 1.0};

    slip_states sst[N_WHEELS];
    tire_output tire[N_WHEELS];

    // prepare output file
    FILE *f = fopen("examples/out/output.csv", "w");
    if (f == NULL) { perror("examples/out/output.csv"); return 1; }

    fprintf(f, "time,"
           "kappa_fl, alpha_fl, kappa_fr, alpha_fr,"
           "kappa_rl, alpha_rl, kappa_rr, alpha_rr,"
           "fx_fl, fx_fr, fx_rl, fx_rr," 
           "fy_fl, fy_fr, fy_rl, fy_rr,"
           "mx_fl, mx_fr, mx_rl, mx_rr,"
           "my_fl, my_fr, my_rl, my_rr,"
           "mz_fl, mz_fr, mz_rl, mz_rr\n");

    // simulation
    for (long i = 0; i <= n_steps; i++) {
        double veh[4] = { data[i][REF_YAW_RATE], data[i][REF_BETA], data[i][REF_V], data[i][STEERING_WHEEL_ANGLE] };

        // get nessessary inputs from measurement data
        calc_wheel_velocities(w[0], w[1], w[2], w[3], veh);

        for (int k = 0; k < N_WHEELS; k++) {
            w[k][3] = camber_sign[k] * data[i][REF_CAMBER_FL + k];
            w[k][4] = w[k][1] / 0.325;

            // transient slip states, then forces and torques (combined slip)
            sst[k]  = calc_slipstates(sk[k], w[k], &MF52_225_45_R18);
            tire[k] = calc_tire(w[k], sst[k], &MF52_225_45_R18);
        }

        // write one line, column order as in the header
        fprintf(f, "%.4f", time);
        for (int k = 0; k < N_WHEELS; k++) fprintf(f, ",%.6f,%.6f", sst[k].long_slip, sst[k].slip_angle);
        for (int k = 0; k < N_WHEELS; k++) fprintf(f, ",%.6f", tire[k].fx);
        for (int k = 0; k < N_WHEELS; k++) fprintf(f, ",%.6f", tire[k].fy);
        for (int k = 0; k < N_WHEELS; k++) fprintf(f, ",%.6f", tire[k].mx);
        for (int k = 0; k < N_WHEELS; k++) fprintf(f, ",%.6f", tire[k].my);
        for (int k = 0; k < N_WHEELS; k++) fprintf(f, ",%.6f", tire[k].mz);
        fprintf(f, "\n");

        if (i == n_steps) break;

        /* ---------- tyre deformation calculation ---------- */
        // every wheel starts from the same time, time itself advances once per step, just a "fix" for the used solver
        for (int k = 0; k < N_WHEELS; k++) {
            t = time;
            ode4(deformation_dyn, &t, sk[k], w[k], DIM, &dt, &MF52_225_45_R18);
        }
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