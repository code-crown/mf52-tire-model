/* slip.c - minimal tire simulation example
 *
 * integrates the tire deformation states of all four wheels for one time step
 * (ode4) and computes the resulting slip states (long. slip, slip angle)
 * with the mf52 tire model and the michelin 225/45 r18 parameter set.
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
           "kappa_fl, alpha_fl, kappa_fr, alpha_fr,"
           "kappa_rl, alpha_rl, kappa_rr, alpha_rr,"
           "fx_fl, fx_fr, fx_rl, fx_rr," 
           "fy_fl, fy_fr, fy_rl, fy_rr,"
           "mz0_fl, mz0_fr, mz0_rl, mz0_rr\n");

    // simulation
    for (long i = 0; i <= n_steps; i++) {
        double veh[4] = { data[i][REF_YAW_RATE], data[i][REF_BETA], data[i][REF_V], data[i][STEERING_WHEEL_ANGLE] };

        // get nessessary inputs from measurement data
        calc_wheel_velocities(w_fl, w_fr, w_rl, w_rr, veh);
        w_fl[3] = -data[i][REF_CAMBER_FL];  w_fr[3] = data[i][REF_CAMBER_FR];
        w_rl[3] = -data[i][REF_CAMBER_RL];  w_rr[3] = data[i][REF_CAMBER_RR];
        w_fl[4] = w_fl[1] / 0.325;  w_fr[4] = w_fr[1] / 0.325;
        w_rl[4] = w_rl[1] / 0.325;  w_rr[4] = w_rr[1] / 0.325;

        /* ---------- transient slip state calculation ---------- */
        sst_fl = calc_slipstates (sk_fl, w_fl, &MF52_225_45_R18);
        sst_fr = calc_slipstates (sk_fr, w_fr, &MF52_225_45_R18);
        sst_rl = calc_slipstates (sk_rl, w_rl, &MF52_225_45_R18);
        sst_rr = calc_slipstates (sk_rr, w_rr, &MF52_225_45_R18);

        /* ---------- steady state longitudinal calculation ---------- */
        // long force pure slip
        double fx0_fl = calc_pure_long_force(w_fl, sst_fl.long_slip, &MF52_225_45_R18);
        double fx0_fr = calc_pure_long_force(w_fr, sst_fr.long_slip, &MF52_225_45_R18);
        double fx0_rl = calc_pure_long_force(w_rl, sst_rl.long_slip, &MF52_225_45_R18);
        double fx0_rr = calc_pure_long_force(w_rr, sst_rr.long_slip, &MF52_225_45_R18);

        // long force combined slip -> fx0 * gxal
        double fx_fl = calc_combined_long_force(w_fl, fx0_fl, sst_fl, &MF52_225_45_R18);
        double fx_fr = calc_combined_long_force(w_fr, fx0_fr, sst_fr, &MF52_225_45_R18);
        double fx_rl = calc_combined_long_force(w_rl, fx0_rl, sst_rl, &MF52_225_45_R18);
        double fx_rr = calc_combined_long_force(w_rr, fx0_rr, sst_rr, &MF52_225_45_R18);

        /* ---------- steady state lateral calculation ---------- */
        // long force pure slip
        double fy0_fl = calc_pure_lat_force(w_fl, sst_fl.slip_angle, &MF52_225_45_R18);
        double fy0_fr = calc_pure_lat_force(w_fr, sst_fr.slip_angle, &MF52_225_45_R18);
        double fy0_rl = calc_pure_lat_force(w_rl, sst_rl.slip_angle, &MF52_225_45_R18);
        double fy0_rr = calc_pure_lat_force(w_rr, sst_rr.slip_angle, &MF52_225_45_R18);

        double fy_fl = calc_combined_lat_force(w_fl, fy0_fl, sst_fl, &MF52_225_45_R18);
        double fy_fr = calc_combined_lat_force(w_fr, fy0_fr, sst_fr, &MF52_225_45_R18);
        double fy_rl = calc_combined_lat_force(w_rl, fy0_rl, sst_rl, &MF52_225_45_R18);
        double fy_rr = calc_combined_lat_force(w_rr, fy0_rr, sst_rr, &MF52_225_45_R18);

        /* ---------- steady state torque calculation ---------- */
        double mz0_fl = calc_pure_aligning_trq(w_fl, sst_fl.slip_angle, fy0_fl, &MF52_225_45_R18);
        double mz0_fr = calc_pure_aligning_trq(w_fr, sst_fr.slip_angle, fy0_fr, &MF52_225_45_R18);
        double mz0_rl = calc_pure_aligning_trq(w_rl, sst_rl.slip_angle, fy0_rl, &MF52_225_45_R18);
        double mz0_rr = calc_pure_aligning_trq(w_rr, sst_rr.slip_angle, fy0_rr, &MF52_225_45_R18);

        fprintf(f, "%.4f,"
           "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
           "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
           "%.6f,%.6f,%.6f,%.6f\n",
            time,
            sst_fl.long_slip, sst_fl.slip_angle,
            sst_fr.long_slip, sst_fr.slip_angle,
            sst_rl.long_slip, sst_rl.slip_angle,
            sst_rr.long_slip, sst_rr.slip_angle,
            fx_fl, fx_fr, fx_rl, fx_rr,
            fy_fl, fy_fr, fy_rl, fy_rr,
            mz0_fl, mz0_fr, mz0_rl, mz0_rr
        );

         if (i == n_steps) break;

        /* ---------- tyre defomartion calculation ---------- */
        // every wheel starts from the same time, time itself advances once per step, just a "fix" for the used solver
        t = time; ode4(deformation_dyn, &t, sk_fl, w_fl, DIM, &dt, &MF52_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_fr, w_fr, DIM, &dt, &MF52_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_rl, w_rl, DIM, &dt, &MF52_225_45_R18);
        t = time; ode4(deformation_dyn, &t, sk_rr, w_rr, DIM, &dt, &MF52_225_45_R18);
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