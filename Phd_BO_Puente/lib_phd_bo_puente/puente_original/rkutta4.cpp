#include "variables.h"
#include "funciones.h"

void rk4(const dbl_t *y, const dbl_t *dydx, dbl_t x,
         dbl_t h, dbl_t TB, dbl_t mp,dbl_t k,
         const dbl_t *colpoints,
         const dbl_t **Q, const dbl_t **R, dbl_t *yout){

    int i;
    dbl_t xh,hh,h6;
    dbl_t *dym=new dbl_t[Nvar];
    dbl_t *dyt=new dbl_t[Nvar];
    dbl_t *yt=new dbl_t[Nvar];


    hh=h*0.5;

    h6=h/6.0;

    xh=x+hh;


    for(i=1;i<Nvar;i++)
        yt[i]=y[i]+hh*dydx[i];

    derivada(xh,yt,TB,mp, k,colpoints,Q,R,dyt);

    for(i=1;i<Nvar;i++)
        yt[i]=y[i]+hh*dyt[i];

    derivada(xh,yt,TB,mp,k,colpoints,Q,R,dym);

    for(i=1;i<Nvar;i++){
        yt[i]=y[i]+h*dym[i];
        dym[i] += dyt[i];
    }

    derivada(x+h,yt,TB,mp,k,colpoints,Q,R,dyt);


    for(i=1;i<Nvar;i++)
        yout[i]=y[i]+h6*(dydx[i]+dyt[i]+2.0*dym[i]);


    delete[] dym;
    delete[] dyt;
    delete[] yt;

}  
