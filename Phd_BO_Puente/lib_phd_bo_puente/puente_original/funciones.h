#ifndef FUNCIONES_H
#define FUNCIONES_H

#include "variables.h"
#include <ostream>

void derivada(dbl_t t, const dbl_t *y,dbl_t TB, dbl_t mp,dbl_t k,
              const dbl_t *colpoints, const dbl_t **Q, const dbl_t **R, dbl_t *dydt);

void rk4(const dbl_t *y, const dbl_t *dydx,dbl_t x,dbl_t h, dbl_t TB, dbl_t mp,dbl_t k,
         const dbl_t *colpoints, const dbl_t **Q, const dbl_t **R,dbl_t *yout);

void rkqc(const dbl_t *y, const dbl_t *dydx, dbl_t *x,dbl_t htry,dbl_t eps, const dbl_t *yscal,
          dbl_t *hdid, dbl_t *hnext,dbl_t TB, dbl_t mp, dbl_t k,
          const dbl_t *colpoints, const dbl_t **Q, const dbl_t **R, dbl_t *yout);

//std::ostream& operator<<(std::ostream& os, ldbl_t d);

#endif // FUNCIONES_H
