#include "include/orbit/dynamics.h"
#include "spice/SpiceUsr.h"
#include "include/orbit/mercury_gravity.h"
#include "include/body_constants.h"
#include <stddef.h>
#include "include/astro_types.hpp"

#define AU_KM      149597870.7        /* 1 АЕ в км */
#define DAY_SEC    86400.0            /* 1 сутки в секундах */
#define V_SCALE    (AU_KM / DAY_SEC)  /* Масштаб скорости (км/с в АЕ/сутки) */

/* Скорость света в АЕ/сутки */
#define C_LIGHT    173.1446326846663

const char *BODY_NAMES[N_BODIES] = {
    "SUN", "MERCURY", "VENUS", "EARTH", "MARS BARYCENTER",
    "JUPITER BARYCENTER", "SATURN BARYCENTER", "MOON",
    "URANUS BARYCENTER", "NEPTUNE BARYCENTER", "PLUTO BARYCENTER"
};

const double BODY_GM[N_BODIES] = {
    BODY_GM_SUN_AU3_DAY2,
    BODY_GM_MERCURY_AU3_DAY2, /* Mercury: consistent with HgM009.sha */
    BODY_GM_VENUS_AU3_DAY2,
    BODY_GM_EARTH_AU3_DAY2,
    BODY_GM_MARS_AU3_DAY2,
    BODY_GM_JUPITER_AU3_DAY2,
    BODY_GM_SATURN_AU3_DAY2,
    BODY_GM_MOON_AU3_DAY2,
    BODY_GM_URANUS_AU3_DAY2,
    BODY_GM_NEPTUNE_AU3_DAY2,
    BODY_GM_PLUTO_AU3_DAY2
};



static void get_body_states(double et_sec, double X[N_BODIES][3], double V[N_BODIES][3], double A[N_BODIES][3]) {
    double state[6], lt;
    for (int b = 0; b < N_BODIES; ++b) {
        spkezr_c(BODY_NAMES[b], et_sec, "J2000", "NONE", "SSB", state, &lt);
        for (int k = 0; k < 3; ++k) {
            X[b][k] = state[k] / AU_KM;            
            V[b][k] = state[k+3] / V_SCALE;        
        }
    }
    for (int b = 0; b < N_BODIES; ++b) {
        A[b][0] = A[b][1] = A[b][2] = 0.0;
        for (int c = 0; c < N_BODIES; ++c) {
            if (c == b) continue;
            double d_cb[3];
            vsub(X[c], X[b], d_cb);
            double r_bc = vnorm(d_cb);
            double f = BODY_GM[c] / (r_bc * r_bc * r_bc);
            A[b][0] += f * d_cb[0];
            A[b][1] += f * d_cb[1];
            A[b][2] += f * d_cb[2];
        }
    }
}

static void eih_acceleration(const double x_A[3], const double v_A[3],
                             const double X[N_BODIES][3], const double V[N_BODIES][3], const double A[N_BODIES][3],
                             int self_idx, double acc_A[3]) 
{
    const double c2 = C_LIGHT * C_LIGHT;
    acc_A[0] = acc_A[1] = acc_A[2] = 0.0;
    double v_A_sq = vdot(v_A, v_A);

    double sum_C_A = 0.0;
    for (int c = 0; c < N_BODIES; ++c) {
        if (c == self_idx) continue;
        double d_ac[3];
        vsub(X[c], x_A, d_ac);
        sum_C_A += BODY_GM[c] / vnorm(d_ac);
    }

    for (int b = 0; b < N_BODIES; ++b) {
        if (b == self_idx) continue;

        const double *x_B = X[b];
        const double *v_B = V[b];
        const double *a_B = A[b];
        double Gm_B = BODY_GM[b];

        double x_AB[3], x_BA[3];
        vsub(x_A, x_B, x_AB);
        vsub(x_B, x_A, x_BA);

        double r_AB = vnorm(x_AB);
        double r_AB_sq = r_AB * r_AB;

        double n_AB[3] = { x_AB[0]/r_AB, x_AB[1]/r_AB, x_AB[2]/r_AB };
        double n_BA[3] = { x_BA[0]/r_AB, x_BA[1]/r_AB, x_BA[2]/r_AB };

        double v_B_sq = vdot(v_B, v_B);
        double vA_dot_vB = vdot(v_A, v_B);
        double nAB_dot_vB = vdot(n_AB, v_B);

        double sum_C_B = 0.0;
        for (int c = 0; c < N_BODIES; ++c) {
            if (c == b) continue;
            double d_bc[3];
            vsub(X[c], x_B, d_bc);
            sum_C_B += BODY_GM[c] / vnorm(d_bc);
        }

        double xBA_dot_aB = vdot(x_BA, a_B);

        double bracket =
              v_A_sq
            + 2.0 * v_B_sq
            - 4.0 * vA_dot_vB
            - 1.5 * (nAB_dot_vB * nAB_dot_vB)
            - 4.0 * sum_C_A
            - sum_C_B
            + 0.5 * xBA_dot_aB;

        double factor_scalar = (Gm_B / r_AB_sq) * (1.0 + bracket / c2);
        acc_A[0] += factor_scalar * n_BA[0];
        acc_A[1] += factor_scalar * n_BA[1];
        acc_A[2] += factor_scalar * n_BA[2];

        double v_diff_term[3] = {
            4.0 * v_A[0] - 3.0 * v_B[0],
            4.0 * v_A[1] - 3.0 * v_B[1],
            4.0 * v_A[2] - 3.0 * v_B[2]
        };
        double nAB_dot_vdiff = vdot(n_AB, v_diff_term);
        double factor3 = (1.0 / c2) * (Gm_B / r_AB_sq) * nAB_dot_vdiff;

        acc_A[0] += factor3 * (v_A[0] - v_B[0]);
        acc_A[1] += factor3 * (v_A[1] - v_B[1]);
        acc_A[2] += factor3 * (v_A[2] - v_B[2]);

        double factor4 = 3.5 / c2 * (Gm_B / r_AB);
        acc_A[0] += factor4 * a_B[0];
        acc_A[1] += factor4 * a_B[1];
        acc_A[2] += factor4 * a_B[2];
    }
}

/* Внутренний расчёт первых шести физических производных для rhs(). */
static void computePhysicalDynamics(double et_days,
                                 const double y[STATE_DIM],
                                 double dydt[STATE_DIM],
                                 const double X[N_BODIES][3],
                                 const double V[N_BODIES][3],
                                 const double A[N_BODIES][3],
                                 const double cached_harmonics[3]) {
    double r_rel[3] = { y[0], y[1], y[2] };
    double v_rel[3] = { y[3], y[4], y[5] };

    double r_msg[3], v_msg[3];
    for (int k = 0; k < 3; k++) {
        r_msg[k] = X[1][k] + r_rel[k]; /* 1 = MERCURY */
        v_msg[k] = V[1][k] + v_rel[k];
    }

    double a_msg[3];
    eih_acceleration(r_msg, v_msg, X, V, A, -1, a_msg);

    double a_merc[3];
    eih_acceleration(X[1], V[1], X, V, A, 1, a_merc);

    dydt[0] = v_rel[0];
    dydt[1] = v_rel[1];
    dydt[2] = v_rel[2];

    double a_harmonics_j2000[3] = {0.0, 0.0, 0.0};
    if (cached_harmonics != NULL) {
        a_harmonics_j2000[0] = cached_harmonics[0];
        a_harmonics_j2000[1] = cached_harmonics[1];
        a_harmonics_j2000[2] = cached_harmonics[2];
    } else if (!mercury_gravity_acceleration(et_days, r_rel,
                                            a_harmonics_j2000)) {
        a_harmonics_j2000[0] = 0.0;
        a_harmonics_j2000[1] = 0.0;
        a_harmonics_j2000[2] = 0.0;
    }

    dydt[3] = a_msg[0] - a_merc[0] + a_harmonics_j2000[0];
    dydt[4] = a_msg[1] - a_merc[1] + a_harmonics_j2000[1];
    dydt[5] = a_msg[2] - a_merc[2] + a_harmonics_j2000[2];
}

void rhs(double et_days,
         const double y[AUGMENTED_STATE_DIM],
         double dydt[AUGMENTED_STATE_DIM]) {
    double X[N_BODIES][3], V[N_BODIES][3], A[N_BODIES][3];
    get_body_states(et_days * DAY_SEC, X, V, A);

    /* Первые шесть компонент — обычные уравнения движения. */
    double baseHarmonics[3] = {0.0, 0.0, 0.0};
    mercury_gravity_acceleration(et_days, y, baseHarmonics);
    computePhysicalDynamics(et_days, y, dydt, X, V, A, baseHarmonics);

    double jacobian[STATE_DIM][STATE_DIM];
    const double positionStep = 1.0e-8; /* AU */
    const double velocityStep = 1.0e-8; /* AU/day */

    for (int column = 0; column < STATE_DIM; ++column) {
        double plusState[STATE_DIM];
        double minusState[STATE_DIM];
        double plusDerivative[STATE_DIM];
        double minusDerivative[STATE_DIM];

        for (int k = 0; k < STATE_DIM; ++k) {
            plusState[k] = y[k];
            minusState[k] = y[k];
        }

        const double step = (column < 3) ? positionStep : velocityStep;
        plusState[column] += step;
        minusState[column] -= step;

        const double* cachedHarmonics = (column >= 3) ? baseHarmonics : NULL;
        computePhysicalDynamics(et_days, plusState, plusDerivative,
                            X, V, A, cachedHarmonics);
        computePhysicalDynamics(et_days, minusState, minusDerivative,
                            X, V, A, cachedHarmonics);

        for (int row = 0; row < STATE_DIM; ++row) {
            jacobian[row][column] =
                (plusDerivative[row] - minusDerivative[row]) / (2.0 * step);
        }
    }

    for (int row = 0; row < STATE_DIM; ++row) {
        for (int column = 0; column < STATE_DIM; ++column) {
            double sum = 0.0;
            for (int k = 0; k < STATE_DIM; ++k) {
                const int phiIndex = STATE_DIM + k * STATE_DIM + column;
                sum += jacobian[row][k] * y[phiIndex];
            }
            dydt[STATE_DIM + row * STATE_DIM + column] = sum;
        }
    }
}
