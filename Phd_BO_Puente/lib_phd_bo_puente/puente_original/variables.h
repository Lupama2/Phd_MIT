#ifndef VARIABLES_H
#define VARIABLES_H

#include <vector>

//Agustin
#if 0
typedef long dbl_t ldbl_t;
#else
typedef long double ldbl_t;
typedef long double dbl_t;
#endif

//t: tiempo
//vector y: y[1]-> radio, y[2]-> velocidad, y[3]-> temperatura , y[4]-> nh2o, y[5]-> TLi
//nt: cantidad de particulas totales (y[4]+nAr)
//T: temperatura en el interior de la burbuja
//TB: temperatura del gas en la superficie de la burbuja
//mp: es la evaporacion neta en la pared de la burbuja por unidad de area y undad de tiempo (kg/(m^2*seg))
//k: conductivad termica
//landa: el camino libre medio
//dydt: el vector que tiene las derivadas respecto del tiempo del vector y; dydt[1]=velocidad; dydt[2]=aceleracion

extern dbl_t Rg,Na,sigma,mu,rol,n,Pinf,pvap0,cl,sigmap,Cvh2o,CvAr,CvO2,CvN2,Ri,RAr,Dif,f,gama;
extern dbl_t Mh2o,MAr,MO2,MN2,MH2,MH,MO,MOH,MN,MNH,MNH2,MNH3,MN2H,MNO,MNO2,MN2O,MHNO;
extern dbl_t Amp2,w2,fi2,frec2;
extern dbl_t Amp_1,fi_1, Amp_2,fi_2, Amp_3,fi_3;
extern std::vector<dbl_t> Amp_list;
extern std::vector<dbl_t> f_list;
extern dbl_t sigma_delta, Amp_delta_1,fi_delta_1, Amp_delta_2,fi_delta_2, Amp_delta_3,fi_delta_3, Amp_delta_4,fi_delta_4, Amp_delta_5,fi_delta_5;
extern dbl_t e0,L,kl,cpl,Tinf,T0;
extern dbl_t a_h2o,a_Ar,b_h2o,b_Ar,a_Arh2o,b_Arh2o;
extern dbl_t nt0Ar,nh2o0;
extern dbl_t ngas0,nh2o0,nh20,nh0,no0,no20,noh0,nn0,nnh0,nnh20,nnh30,nn2h0;
extern dbl_t nno0,nno20,nn2o0,nhno0,nn20,nar0,nh2o20,nho20;
extern dbl_t alfaM,ap,alfae,K,Rv;
//extern int N,Npoints;
extern int rapidez,modelo;
extern dbl_t k1H2,k1H,k1O,k1O2,k1OH,k1h2o,k1N,k1NH,k1NH2,k1NH3,k1N2H,k1NO,k1NO2,k1N2O,k1HNO,k1N2,k1Ar;
extern dbl_t k2H2,k2H,k2O,k2O2,k2OH,k2h2o,k2N,k2NH,k2NH2,k2NH3,k2N2H,k2NO,k2NO2,k2N2O,k2HNO,k2N2,k2Ar;
//extern const int NCh,NCh2,NCh3;//numero de polinomios que uso para calcular la T(r,t)
//extern int Nint,NumEsp; //numero de intervalos para integrar las funciones
extern dbl_t nu;
extern int nn;
extern int yndis;
extern dbl_t qpmax,tp;
extern dbl_t ngas0;
extern dbl_t Intensidad,duracion;
extern int yndisoc,yndif;
extern dbl_t Ppert;

extern dbl_t ap,alfae,K,n,Tinf; //El nodo parametros.cpp tiene que es c/u de estos valores
extern dbl_t ap,alfae,K,n,Tinf; //El nodo parametros.cpp tiene que es c/u de estos valores
extern dbl_t ap,alfae,K,n,Tinf; //El nodo parametros.cpp tiene que es c/u de estos valores

extern dbl_t Mh2o,MAr,MO2,MN2,MH2,MH,MO,MOH,MN,MNH,MNH2,MNH3,MN2H,MNO,MNO2,MN2O,MHNO;
extern dbl_t k1H2,k1H,k1O,k1O2,k1OH,k1h2o,k1N,k1NH,k1NH2,k1NH3,k1N2H,k1NO,k1NO2,k1N2O,k1HNO,k1N2,k1Ar;
extern dbl_t k2H2,k2H,k2O,k2O2,k2OH,k2h2o,k2N,k2NH,k2NH2,k2NH3,k2N2H,k2NO,k2NO2,k2N2O,k2HNO,k2N2,k2Ar;
extern dbl_t Na;
extern dbl_t t1,t2,t5,t6,t15,t16,t33,t34,t39;

extern int Nvar;
extern dbl_t hmin;

extern dbl_t eps,stop,step,tfin;
extern dbl_t Ri,R0i,Vi,T0,nt0h2o,nt0Ar,RAr,P0;
extern dbl_t ngas0,nh2o0,nh20,nh0,no0,no20,noh0,nn0,nnh0,nnh20,nnh30,nn2h0,nno0,nno20,nn2o0,nhno0,nn20,nar0,nh2o20,nho20;
extern dbl_t ap,alfaM,alfae,e0;
extern dbl_t sigmap,Na,Rg,Rv,n,kl,cpl,rol,Tinf,T_bc_i,T_li_i,L,sigma,mu,nu,K,alfa;
extern dbl_t Mh2o,MAr,MO2,MN2,MH2,MH,MO,MOH,MN,MNH,MNH2,MNH3,MN2H,MNO,MNO2,MN2O,MHNO;
extern dbl_t cl,f,w2,fi2,Amp2,frec2;
extern dbl_t Amp_1,f_1,fi_1, Amp_2,f_2,fi_2, Amp_3,f_3,fi_3;
extern dbl_t sigma_delta, Amp_delta_1,fi_delta_1, Amp_delta_2,fi_delta_2, Amp_delta_3,fi_delta_3, Amp_delta_4,fi_delta_4, Amp_delta_5,fi_delta_5;
extern dbl_t gama, Rh2o, avw,Pinf;
extern dbl_t Cvh2o,CvAr,CvO2,CvN2;
extern dbl_t Tc,Pc;
extern dbl_t Tmin,Tmax;
extern dbl_t epsilon;
extern dbl_t mpmin,mpmax;
extern dbl_t a_h2o,a_Ar,b_h2o,b_Ar,a_Arh2o,b_Arh2o;
extern dbl_t a1,a2,a3,a4;
extern dbl_t k1H2,k1H,k1O,k1O2,k1OH,k1h2o,k1N,k1NH,k1NH2,k1NH3,k1N2H,k1NO,k1NO2,k1N2O,k1HNO,k1N2,k1Ar;
extern dbl_t k2H2,k2H,k2O,k2O2,k2OH,k2h2o,k2N,k2NH,k2NH2,k2NH3,k2N2H,k2NO,k2NO2,k2N2O,k2HNO,k2N2,k2Ar;
extern dbl_t Dif,DN2,DO2,DAr;
extern int modelo;
extern int rapidez;
extern int NCh,NCh2,NCh3;
extern int Nsalida;
extern int N,Npoints,Ndatos,NumEsp;
extern int numciclos,nn;
extern dbl_t beta_coef, pvap0;
extern dbl_t Ab1,Ab2,Ab3,Ab4,Ab5,Ab6,Cb1,Cb2,Cb3,Cb4,Cb5,Cb6,betab1,betab2,betab3,betab4,betab5,betab6;
extern dbl_t C0N2,C0O2,C0Ar;
extern dbl_t Rmax;
extern dbl_t tminexp,tmaxexp;
extern dbl_t Cmin,Cmax;
extern dbl_t hP,qe,ep0,landa2,Eion,me,ctr,dtr;
extern dbl_t Intensidad,duracion;
extern dbl_t nh2o0,ngas0;
extern ldbl_t hPlanck,clight;
extern int iespectro;
extern ldbl_t lambdapuntos;
extern ldbl_t TempCorte;
extern int RayTay;
extern int Npulso,ConPulso;
extern ldbl_t CTR,DTR,E2,Z,EION;

// Frecuencia de guardado para res6.dat / out9
extern dbl_t nsal_interval;

//extern const int Nsalida;

extern int iteracion;


#endif // VARIABLES_H
