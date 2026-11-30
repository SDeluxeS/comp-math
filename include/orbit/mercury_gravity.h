#ifndef MERCURY_GRAVITY_H
#define MERCURY_GRAVITY_H

#ifdef __cplusplus
extern "C" {
#endif


#define MERCURY_GM_AU3_DAY2 4.912499083282356e-11

int mercury_gravity_init(const char *coefficient_file);

int mercury_gravity_acceleration(double et_days,
                                 const double r_j2000_au[3],
                                 double a_j2000_au_day2[3]);

#ifdef __cplusplus
}
#endif

#endif
