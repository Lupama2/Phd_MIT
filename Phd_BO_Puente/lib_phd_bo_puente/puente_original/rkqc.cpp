//#include <conio.h>
#include <stdio.h>
#include <math.h>
#include "variables.h"
#include "funciones.h"


#define PGROW -0.20
#define PSHRNK -0.25
#define FCOR 0.06666666		/* 1.0/15.0 */
#define SAFETY 0.9
#define ERRCON 6.0e-4


void rkqc(const dbl_t *y, const dbl_t *dydx, dbl_t *x,dbl_t htry,dbl_t eps, const dbl_t *yscal,
          dbl_t *hdid, dbl_t *hnext,dbl_t TB, dbl_t mp, dbl_t k,
          const dbl_t *colpoints, const dbl_t **Q, const dbl_t **R, dbl_t *yout) {

    int i;
    dbl_t xsav,hh,h,temp,errmax;

    //sacar de dentro de la funcion(opt)
    dbl_t *dysav=new dbl_t[Nvar];
    dbl_t *ysav=new dbl_t[Nvar];
    dbl_t *ytemp=new dbl_t[Nvar];
    dbl_t *dydxp=new dbl_t[Nvar];

    xsav=(*x);

    for(i=1;i<Nvar;i++){
        ysav[i]=y[i];
        dysav[i]=dydx[i];
    }

    h=htry;

    while (h>hmin){

        hh=0.5*h;

        rk4(ysav,dysav,xsav,hh,TB,mp,k,colpoints,Q,R,ytemp);

        *x=xsav+hh;

        derivada(*x,ytemp,TB,mp,k,colpoints,Q,R,dydxp);

        rk4(ytemp,dydxp,*x,hh,TB,mp,k,colpoints,Q,R,yout);

        *x=xsav+h;

        if (*x == xsav) printf("Step size too small in routine RKQC \n");

        rk4(ysav,dysav,xsav,h,TB,mp,k,colpoints,Q,R,ytemp);

        errmax=0.0;

        for (i=1;i<Nvar;i++){
            ytemp[i]=yout[i]-ytemp[i];
            temp=fabs(ytemp[i]/yscal[i]);
            if (errmax < temp)
                errmax=temp;
        }	/*for*/

        errmax= errmax/eps;

        if (errmax <= 1.0){
            *hdid=h;
            *hnext=(errmax > ERRCON ? SAFETY*h*exp(PGROW*log(errmax)) : 4.0*h);

            break;

        }	/*if*/

        h=SAFETY*h*exp(PSHRNK*log(errmax));

    }

    for(i=1;i<Nvar;i++)
        yout[i] = yout[i]+ytemp[i]*FCOR;



    delete[] dysav;
    delete[] ysav;
    delete[] ytemp;
    delete[] dydxp;

}

#undef PGROW
#undef PSHRNK
#undef FCOR
#undef SAFETY
#undef ERRCON

