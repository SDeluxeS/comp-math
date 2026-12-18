#ifndef DYNAMICS_H
#define DYNAMICS_H

#ifdef __cplusplus
extern "C" {
#endif
/* Шесть компонент физического состояния и 36 компонент матрицы Phi. */
#define STATE_DIM 6
#define VARIATIONAL_DIM 6
#define AUGMENTED_STATE_DIM (STATE_DIM + VARIATIONAL_DIM * VARIATIONAL_DIM)

/* Количество возмущающих тел Солнечной системы */
#define N_BODIES  11

/* Объявление глобальных массивов */
extern const char *BODY_NAMES[N_BODIES];
extern const double BODY_GM[N_BODIES];

/* Единая правая часть: состояние (6) + матрица чувствительности Phi (36). */
void rhs(double et, const double y[AUGMENTED_STATE_DIM],
         double dydt[AUGMENTED_STATE_DIM]);


#ifdef __cplusplus
}
#endif

#endif

