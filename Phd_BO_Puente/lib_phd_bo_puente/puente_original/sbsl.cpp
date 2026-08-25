//---------------------------------------------------------------------------

//#pragma hdrstop

//---------------------------------------------------------------------------

//#pragma argsused

#include "variables.h"
//#include <vcl.h>
#include<math.h>
#include <iostream>
#include <array>
#include <vector>
//#include <conio.h>
#include <stdio.h>
#include <stdlib.h>
#include <fstream>
#include <iomanip>
#include "funciones.h"
#include <filesystem>  // C++17
namespace fs = std::filesystem;

#define SAVE_ALL_DATA6 false

//***************INICIO DE LLAMADO DE FUNCIONES*********************************


void parametros();
void parametros_from_json(const std::string &json_file);

dbl_t min(dbl_t arg1, dbl_t arg2);
dbl_t fact (int n);
dbl_t erf(dbl_t omega,int N);
dbl_t calculamp(dbl_t mpmin,dbl_t mpmax,dbl_t epsilon, dbl_t pvap, dbl_t pv,
                 dbl_t T,dbl_t TLi,dbl_t TB,int N);
dbl_t calculaTBT(dbl_t Tmin,dbl_t Tmax,dbl_t epsilon,dbl_t TLi,dbl_t k,
                  dbl_t lth,dbl_t np,dbl_t T,dbl_t m);
dbl_t calculaTBY(dbl_t Tmin,dbl_t Tmax,dbl_t epsilon,dbl_t TLi,dbl_t k,
                  dbl_t landa,dbl_t np,dbl_t T,dbl_t m);
dbl_t calculaTBHP(dbl_t Tmin,dbl_t Tmax,dbl_t epsilon,dbl_t TLi,dbl_t qpp,
                   dbl_t np,dbl_t m);
dbl_t calculaCinfCsat2(dbl_t Cmin,dbl_t Cmax,dbl_t epsilon,dbl_t f1,
                        dbl_t f2,dbl_t f3,dbl_t f4,dbl_t f5,dbl_t f6,
                        dbl_t f7,dbl_t f8, dbl_t f9,dbl_t nt,dbl_t porcgn,
                        dbl_t porcn2,dbl_t porco2);
dbl_t PolCheb(dbl_t y, int NCh);
dbl_t DerPCheb(dbl_t y, int NCh);
dbl_t DerSCheb(dbl_t y, int NCh);

void Conductividad1(dbl_t *k1);
void Conductividad2(dbl_t *k2);
void MasaMolar(dbl_t *Masa);

ldbl_t espectro(ldbl_t RADIUS,ldbl_t TEMPERATURE, ldbl_t NAR,
                     ldbl_t Z,ldbl_t LAMBDA,ldbl_t EION,
                     ldbl_t CTR, ldbl_t DTR, ldbl_t E2);
std::array<dbl_t, 3> pressure_wave(dbl_t t, dbl_t r, const std::vector<dbl_t> &amp_list,
                          const std::vector<dbl_t> &freq_list,
                          dbl_t f_default, dbl_t fi);

//*************FIN DE LLAMADO DE FUNCIONES**************************************



//*************INICIO DE LA PARTE PRINCIPAL*************************************


/**/
//#define _GNU_SOURCE
//#include <fenv.h>
/**/

using namespace std;



int main(int argc, char* argv[]){

    //feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW );

    /*ldb_t test1 = 10;
    ldb_t test2 = 9;

    typedef struct {
        char b[16];
    } pablo_t;

    test1 = mYsqrt(3.14);

    pablo_t esteban = *(pablo_t*)&test1;

    //3f ff e2 d1 0b 3f 6d ee 6b 5a
    for (int k=0 ; k < sizeof(ldb_t) ; k++)
        cout << std::hex << (unsigned int)esteban.b[k] << " ";
    cout << endl;

    return 0;


    cout << sizeof(ldb_t) <<endl;
    //cout << test << test <<endl;
    cout << sizeof(int) <<endl;
    cout << __LDBL_MAX__ << " " << __LDBL_MAX_10_EXP__ << endl;
    cout << ((sqrt(-1) < 1.0e-9) ? "True" : "False") << endl;*/


    // char nombre1[]="res1.dat";
    // char nombre2[]="res2.dat";
    // char nombre3[]="res3.dat";
    // char nombre4[]="res4.dat";
    // char nombre5[]="res5.dat";
    // char nombre6[]="res6.dat";
    // char nombre7[]="res7.dat";


    // ofstream out1(nombre1);
    // if(!out1){
    //     cout<<"no pude abrir el archivo de salida 1"<<endl;
    //     exit(-1);
    // }

    // ofstream out2(nombre2);
    // if(!out2){
    //     cout<<"no pude abrir el archivo de salida 2"<<endl;
    //     exit(-1);
    // }

    // ofstream out3(nombre3);
    // if(!out3){
    //     cout<<"no pude abrir el archivo de salida 3"<<endl;
    //     exit(-1);
    // }

    // ofstream out4(nombre4);
    // if(!out4){
    //     cout<<"no pude abrir el archivo de salida 4"<<endl;
    //     exit(-1);
    // }

    // ofstream out5(nombre5);
    // if(!out5){
    //     cout<<"no pude abrir el archivo de salida 5"<<endl;
    //     exit(-1);
    // }

    // ofstream out6(nombre6);
    // if(!out6){
    //     cout<<"no pude abrir el archivo de salida 6"<<endl;
    //     exit(-1);
    // }

    // ofstream out7(nombre7);
    // if(!out7){
    //     cout<<"no pude abrir el archivo de salida 7"<<endl;
    //     exit(-1);
    // }


    // dbl_t y3old;
    // y3old=0.0;

    int i,j;
    int kk;
    int cont;
    dbl_t sum;

    dbl_t Tmax_reached = -1e300; // inicializado a algo muy bajo


    parametros();

    std::string json_file = "";
    std::string out_dir = ".";
    std::string out_prefix = "";

    if (argc > 1) {
        json_file = argv[1];
        parametros_from_json(json_file); // ya lo tenés hecho
    }
    if (argc > 2) {
        out_dir = argv[2];
    }
    if (argc > 3) {
        out_prefix = argv[3];
    }

    // Crear el directorio si no existe
    fs::create_directories(out_dir);

// Función auxiliar para armar el nombre
    auto make_name = [&](int i) {
        return out_dir + "/" + out_prefix + "res" + std::to_string(i) + ".dat";
    };

    // Crear archivos de salida
    std::ofstream out1(make_name(1));
    if (!out1) { std::cerr << "no pude abrir el archivo de salida 1\n"; return -1; }

    std::ofstream out2(make_name(2));
    if (!out2) { std::cerr << "no pude abrir el archivo de salida 2\n"; return -1; }

    std::ofstream out3(make_name(3));
    if (!out3) { std::cerr << "no pude abrir el archivo de salida 3\n"; return -1; }

    std::ofstream out4(make_name(4));
    if (!out4) { std::cerr << "no pude abrir el archivo de salida 4\n"; return -1; }

    std::ofstream out5(make_name(5));
    if (!out5) { std::cerr << "no pude abrir el archivo de salida 5\n"; return -1; }

    std::ofstream out6(make_name(6));
    if (!out6) { std::cerr << "no pude abrir el archivo de salida 6\n"; return -1; }

    std::ofstream out7(make_name(7));
    if (!out7) { std::cerr << "no pude abrir el archivo de salida 7\n"; return -1; }

    std::ofstream out8(make_name(8));
    if (!out8) { std::cerr << "no pude abrir el archivo de salida 7\n"; return -1; }

    std::ofstream out9(make_name(9));
    if (!out9) { std::cerr << "no pude abrir el archivo de salida 9\n"; return -1; }

    dbl_t *y=new dbl_t[Nvar];
    dbl_t *yout=new dbl_t[Nvar];
    dbl_t *dydx=new dbl_t[Nvar];
    dbl_t *yscal=new dbl_t[Nvar];
    dbl_t *Pl=new dbl_t[10];

    dbl_t *Tiempo=new dbl_t[Nsalida];
    dbl_t *Ann=new dbl_t[Nsalida];
    dbl_t *Bnn=new dbl_t[Nsalida];
    dbl_t *Radio=new dbl_t[Nsalida];


    int NumEspm1=NumEsp+1;

    dbl_t *Masa=new dbl_t[NumEspm1];
    dbl_t *k1=new dbl_t[NumEspm1];
    dbl_t *k2=new dbl_t[NumEspm1];

    dbl_t x,htry,hdid,hnext,xold;
    dbl_t a,b;


    dbl_t *aux=new dbl_t[10];
    dbl_t grad;
    dbl_t DPTCh;

    dbl_t TB;
    //dbl_t ps,ps2;
    dbl_t pg,pvap,pv;
    //dbl_t pgg;
    dbl_t mp;
    dbl_t v, V, np, ntot, ngas;
    dbl_t k;
    dbl_t landa, M, m, qpp;
    dbl_t rog;

    dbl_t Xi,lth;
    int icont,nsal_counter;
    //dbl_t Tmaxx, Vmax, Amax, pmax;
    const int Nvar2 = NCh3 - 1;

    //dbl_t Rprueba,Rgas;

    dbl_t *colpoints=new dbl_t[NCh2];


    dbl_t **Ch;
    Ch = new dbl_t*[NCh2];
    for (j=0; j<=NCh; j++)
        Ch[j] = new dbl_t[NCh2];

    dbl_t **vv;
    vv = new dbl_t*[NCh2];
    for (j=0; j<=NCh; j++)
        vv[j] = new dbl_t[NCh2];

    dbl_t **Q;
    Q = new dbl_t*[NCh2];
    for (j=0; j<=NCh; j++)
        Q[j] = new dbl_t[NCh2];

    dbl_t **R;
    R = new dbl_t*[NCh2];
    for (j=0; j<=NCh; j++)
        R[j] = new dbl_t[NCh2];

    dbl_t pi=3.141592653589;

    ldbl_t *electra=new ldbl_t[long(lambdapuntos+1)];

    ldbl_t RADIUS,TEMPERATURE,NAR;
    ldbl_t LAMBDA;
    ldbl_t plt;
    ldbl_t lambdainicial;
    ldbl_t lambdafinal;
    ldbl_t deltalambda;
    ldbl_t fluencia,fotones,potencia;
    int iLAMBDA;

    //********************INICIALIZACION*****************************************

    //definicion de los puntos de colocacion, donde i=0 corresponde al centro de
    //la burbuja, y i=NCh es y=1, la interfase

    for(i=0;i<=NCh;i++){
        colpoints[i]=cos(pi*dbl_t(NCh-i)/2.0/dbl_t(NCh));
    }

    //matriz que define el sistema de ecuaciones para los coeficientes que
    //acompa�an a los polinomios de Chebyshev

    for(j=0;j<=NCh;j++){
        for(i=0;i<=NCh;i++)
            Ch[i][j]=PolCheb(colpoints[i],2*j);
    }

    //***************************************************************************
    //************************Descomposicion QR**********************************
    //***************************************************************************


    //inicializacion de la matriz Q

    for(i=0;i<=NCh;i++){
        for(j=0;j<=NCh;j++)
            Q[i][j]=0.0;
    }

    //inicializacion de la matriz R

    for(i=0;i<=NCh;i++){
        for(j=0;j<=NCh;j++)
            R[i][j]=0.0;
    }

    if(NCh2>1){

        cont=0;
        sum=0.0;
        while(cont<=NCh){
            sum=sum+Ch[cont][0]*Ch[cont][0];
            cont=cont+1;
        }

        for(kk=0;kk<=NCh;kk++)
            Q[kk][0]=Ch[kk][0]/sqrt(sum);

        R[0][0]=sqrt(sum);

        for(j=1;j<=NCh;j++){

            for(kk=0;kk<=NCh;kk++)
                vv[kk][j]=Ch[kk][j];

            for(i=0;i<=(j-1);i++){

                cont=0;
                while(cont<=NCh){
                    R[i][j]=R[i][j]+Q[cont][i]*Ch[cont][j];
                    cont=cont+1;
                }

                for(kk=0;kk<=NCh;kk++)
                    vv[kk][j]=vv[kk][j]-R[i][j]*Q[kk][i];

            }//fi del for i

            cont=0;
            while(cont<=NCh){
                R[j][j]=R[j][j]+vv[cont][j]*vv[cont][j];
                cont=cont+1;
            }

            R[j][j]=sqrt(R[j][j]);

            for(kk=0;kk<=NCh;kk++)
                Q[kk][j]=vv[kk][j]/R[j][j];

        }//fin del for j
    }

    Rmax=1.0e-6;
    // Tmaxx=Tinf;
    // Vmax=0.0;
    // Amax=0.0;

    //***************************************************************************
    //**********BLOQUE DONDE SE CAMBIAN LOS PARAMETROS***************************
    //***************************************************************************
    //FABIAN

    //alfaM=0.1;
    //Amp=0.0e5;
    //Ri=400.0e-6; //radio maximo que adquier
    //RAr=30.0e-6; //radio de gases no condensables iniciales (O2 H2)
    //Rgas=0.0e-6; nitrogeno
    //Vi=0.;
    //Tinf=293.0;
    //T0=293.0;
    //Intensidad=0.0; //siempre igual a cero en este nodo

    kk=0;

    x=0.0; //Inicializacion del tiempo
    y[0]=0.0;
    y[1]=Ri; //Inicializacion del radio
    y[2]=Vi; //Inicializacion de la velocidad
    y[3]=T_bc_i; // Inicializacion de la temperatura
    y[4]=nh2o0;//cantidad de particulas iniciales de vapor de agua
    y[5]=T_li_i; // Inicializacion de la temperatura de la pared de la burbuja en la cara externa
    //RAr=pow(pow(Ri,3.0)-pow(Rgas,3.0),1./3.0);

    if(NCh3>6){
        for(i=6;i<NCh3;i++)
            y[i]=0.0;
    }

    //   nh2o0=pvap0*(4.0/3.0*pi*pow(Ri,3.0))*Na/Rg/(Tinf);

    y[Nvar2+1]=nh20;
    y[Nvar2+2]=nh0;
    y[Nvar2+3]=no0;
    y[Nvar2+4]=no20;
    y[Nvar2+5]=noh0;
    y[Nvar2+6]=nh2o0;
    y[Nvar2+7]=nn0;
    y[Nvar2+8]=nnh0;
    y[Nvar2+9]=nnh20;
    y[Nvar2+10]=nnh30;
    y[Nvar2+11]=nn2h0;
    y[Nvar2+12]=nno0;
    y[Nvar2+13]=nno20;
    y[Nvar2+14]=nn2o0;
    y[Nvar2+15]=nhno0;
    y[Nvar2+16]=nn20;
    y[Nvar2+17]=nar0;
    y[Nvar2+18]=nh2o20;
    y[Nvar2+19]=nho20;

    //ngas0=Na*P0*4.0/3.0*3.14159*pow(Rgas,3.0)/Rg/T0; //nitrogeno

    y[NCh3+NumEsp]=Ri;
    y[NCh3+NumEsp+1]=0.0;

    //***************************************************************************
    //***************************FIN DEL BLOQUE**********************************
    //***************************************************************************

    for(i=0;i<Nvar;i++)
        yscal[i]=y[1];

    for(i=0;i<10;i++)
        Pl[i]=0.0;

    htry=step; //Inicializacion del paso optativo
    hdid=step; // Inicializacion del paso anterior
    hnext=step; // Inicializacion del paso siguiente

    fluencia=0.0;
    fotones=0.0;

    for(i=0;i<Nsalida;i++){
        Radio[i]=0.0;
        Ann[i]=0.0;
        Bnn[i]=0.0;
    }

    out6<<"tiempo"<<" "<<"radio"<<" "<<"velocidad"<<" "<<"aceleracion"<<" "<<"temperatura"<<" "<<
          "pg"<<" "<<"rho_gas"<<" "<<"nH2"<<" "<<"nH"<<" "<<"nO"<<" "<<"nO2"<<" "<<"nOH"<<" "<<"nH2O"<<" "<<"nN"<<" "<<"nNH"
       <<" "<<"nNH2"<<" "<<"nNH3"<<" "<<"nN2H"<<" "<<"nNO"<<" "<<"nNO2"<<" "<<"nN2O"<<" "<<"nHNO"<<" "<<"nN2"
      <<" "<<"nAr"<<" "<<"nH2O2"<<" "<<"nHO2"<<" "<<"mp"
     <<" "<<endl;

    out7<<"Rmax"<<" "<<"Ri"<<" "<<"tiempo"<<" "<<"radio"<<" "<<"velocidad"<<" "<<"aceleracion"<<" "<<"temperatura"<<" "<<
          "pg"<<" "<<"nH2"<<" "<<"nH"<<" "<<"nO"<<" "<<"nO2"<<" "<<"nOH"<<" "<<"nH2O"<<" "<<"nN"<<" "<<"nNH"
       <<" "<<"nNH2"<<" "<<"nNH3"<<" "<<"nN2H"<<" "<<"nNO"<<" "<<"nNO2"<<" "<<"nN2O"<<" "<<"nHNO"<<" "<<"nN2"
      <<" "<<"nAr"<<" "<<"nH2O2"<<" "<<"nHO2"
     <<" "<<endl;

    out8<<"Tmax_reached"<<" "<<endl;

    out9<<"tiempo"<<" "<<"p_s"<<" "<<"A"<<" "<<"f"<<" "<<endl;

    nsal_counter=0;
    int save_every = (nsal_interval > 0) ? nsal_interval : 1;
    if (nsal_interval <= 0) {
        std::cerr << "nsal_interval <= 0, ajusto a 1 para evitar division por cero\n";
    }

    int iteracion = 0;
    while ((x<=tfin)/* && (!kbhit())*/){

        xold=x;

        // ps=Amp*sin(w*(x+y[1]/cl)-fi);

        // ps2=Amp2*sin(w2*(x+y[1]/cl)-fi2);


        //************************************************************************
        //*********************************calcula el mp**************************
        //************************************************************************

        V=4.0/3.0*pi*pow(y[1],3.0); //volumen total

        MasaMolar(Masa);

        M=0.0;

        /*icont=1;
        while(icont<=NumEsp){
            M=M+(Masa[icont]*y[Nvar2+icont])/Na;
            icont=icont+1;
        }*/
        for( icont=1 ; icont<=NumEsp ; icont++ )
            M += (Masa[icont]*y[Nvar2+icont])/Na;

        if(iespectro!=0){

            RADIUS=y[1]*1.0e6;
            TEMPERATURE=y[3]/10000.0;
            //         NAR=y[Nvar2+17];
            NAR=y[Nvar2+1]+y[Nvar2+4];
            lambdainicial=0.2;
            lambdafinal=0.8;
            deltalambda=(lambdafinal-lambdainicial)/lambdapuntos;

            if (TEMPERATURE>TempCorte){

                potencia=0.0;

                for (iLAMBDA=0;iLAMBDA<=int(lambdapuntos);iLAMBDA++){

                    LAMBDA=lambdainicial+iLAMBDA*deltalambda;
                    plt=espectro(RADIUS,TEMPERATURE,NAR,Z,LAMBDA,EION,CTR,DTR,E2);

                    if(plt<0)
                        plt=0.0;

                    fluencia=fluencia+plt*(deltalambda*1e-6)*hdid;
                    potencia=potencia+plt*(deltalambda*1e-6);
                    fotones=fotones+plt*(deltalambda*1e-6)*hdid/(hPlanck*clight)*(LAMBDA*1.0e-6);
                    electra[iLAMBDA]=electra[iLAMBDA]+plt*hdid;

                    //                if(iespectro==6)
                    //                   out4<<setprecision(12)<<xold<<" "<<(LAMBDA*1.0e-6)<<" "<<plt<<endl;

                }
                if(iespectro==6)
                    out2 << setprecision(12) << " "
                         << (double) xold << " "
                         << (double) potencia << endl;
            }
        }

        //************************************************************************
        //************************************************************************


        rog=M/V;

        /*ntot=0.0;
        icont=1;
        while(icont<=NumEsp){
            ntot=ntot+y[Nvar2+icont];
            icont=icont+1;
        }*/
        for ( icont=1, ntot=0.0 ; icont < NumEsp ; icont++)
            ntot += y[Nvar2+icont];

        ngas=ntot-y[Nvar2+6];

        m=M/ntot; //masa media por particula

        landa=V/(sqrt(2.0)*sigmap*ntot);  //camino libre medio

        v=V/ntot*Na; //volumen molar

        np=ntot/V; //densidad de particulas

        k=0.0;

        Conductividad1(k1);
        Conductividad2(k2);

        /*icont=1;
        while(icont<=NumEsp){
            k=k+(k1[icont]+k2[icont]*y[3])*y[Nvar2+icont]/ntot;
            icont=icont+1;
        }*/
        for ( icont=1 ; icont<=NumEsp ; icont++ )
            k += (k1[icont]+k2[icont]*y[3])*y[Nvar2+icont]/ntot;

        np=ntot/V;

        Xi=k/(8.0/2.0*nh2o0*K+5.0/2.0*nar0*K);

        if(y[2] == 0)
            lth=y[1]/pi;
        else{
            if((y[1]/pi)<(sqrt(y[1]*Xi/fabs(y[2]))))
                lth=y[1]/pi;
            else
                lth=sqrt(y[1]*Xi/fabs(y[2]));
        }

        if(modelo == 1)
            TB= calculaTBY(Tmin,Tmax,epsilon,y[5],k,landa,np,y[3],m);

        if(modelo == 2)
            TB= calculaTBT(Tmin,Tmax,epsilon,y[5],k,lth,np,y[3],m);


        if(modelo == 3){
            grad=0.0;
            j=NCh;
            while(j>=0){
                DPTCh=DerPCheb(1,2*j);
                grad=grad+y[6+j]/y[1]*DPTCh;
                j=j-1;
            }

            TB = calculaTBHP(Tmin,Tmax,epsilon,y[5],grad,np,m);
        }

        if(modelo == 4){
            grad=0.0;
            j=NCh;
            while(j>=2){
                DPTCh=DerPCheb(1,2*j);
                grad=grad+y[6+j]/y[1]*DPTCh;
                j=j-1;
            }

            grad=grad+k*(Tinf-y[3])/lth;

            TB= calculaTBHP(Tmin,Tmax,epsilon,y[5],grad,np,m);

        }

        ngas=ntot-y[Nvar2+6];

        a = a_Ar*(ngas/ntot)*(ngas/ntot)+2.0*a_Arh2o*(ngas/ntot)*(y[Nvar2+6]/ntot)+
                a_h2o*(y[Nvar2+6]/ntot)*(y[Nvar2+6]/ntot);
        //const a de VW promediada con la cantidad de particulas

        b = b_Ar*(ngas/ntot)*(ngas/ntot)+2.0*b_Arh2o*(ngas/ntot)*(y[Nvar2+6]/ntot)+
                b_h2o*(y[Nvar2+6]/ntot)*(y[Nvar2+6]/ntot);
        //const b de VW promediada con la cantidad de particulas

        pg=Rg*y[3]/(v-b)-a/(v*v); //presion del gas

        // pgg=ngas/ntot*pg;

        pvap=pvap0;

        pv=y[Nvar2+6]/ntot*pg; //presion parcial del vapor de agua

        if(rapidez==1)
            mp=alfaM/sqrt(2.0*3.14159*Rv)*(pvap/sqrt(y[5])-pv/sqrt(TB));

        else
            mp=calculamp(mpmin,mpmax,epsilon,pvap,pv,y[3],y[5],TB,N);

        //************************************************************************
        //************************************************************************
        //************************************************************************

        if( SAVE_ALL_DATA6 || (nsal_counter%save_every) == 0){
            out6 << setprecision(12)
                 << (double) xold << " "         // tiempo
                 << (double) y[1] << " "         // radio
                 << (double) y[2] << " "         // velocidad
                 << (double) dydx[2] << " "      // aceleracion
                 << (double) y[3] << " "         // temperatura
                 << (double) pg << " "           // pg
                 << (double) rog << " "          // rho_gas
                 << (double) y[Nvar2+1] << " "   // nH2
                 << (double) y[Nvar2+2] << " "   // nH
                 << (double) y[Nvar2+3] << " "   // nO
                 << (double) y[Nvar2+4] << " "   // nO2
                 << (double) y[Nvar2+5] << " "   // nOH
                 << (double) y[Nvar2+6] << " "   // nH20
                 << (double) y[Nvar2+7] << " "   // nN
                 << (double) y[Nvar2+8] << " "   // nNH
                 << (double) y[Nvar2+9] << " "   // nHN2
                 << (double) y[Nvar2+10] << " "  // nNH3
                 << (double) y[Nvar2+11] << " "  // nN2H
                 << (double) y[Nvar2+12] << " "  // nNO
                 << (double) y[Nvar2+13] << " "  // nNO2
                 << (double) y[Nvar2+14] << " "  // nN2O
                 << (double) y[Nvar2+15] << " "  // nHNO
                 << (double) y[Nvar2+16] << " "  // nN2
                 << (double) y[Nvar2+17] << " "  // nAr
                 << (double) y[Nvar2+18] << " "  // nH2O2
                 << (double) y[Nvar2+19] << " "  // nHO2
                 << (double) mp << " "           // mp
                 << endl;
        }
        //Guardo la presión acústica
        if( SAVE_ALL_DATA6 || (nsal_counter%save_every) == 0){
            std::array<dbl_t, 3> ps_info = pressure_wave(xold, y[1], Amp_list, f_list, f_1, fi_1);
            out9 << setprecision(12)
                 << (double) xold << " "
                 << (double) ps_info[0] << " "
                 << (double) ps_info[1] << " "
                 << (double) ps_info[2] << endl;
        }

        

        //Actualizo la máxima temperatura para luego guardarla
        if (y[3] > Tmax_reached) {
            Tmax_reached = y[3];
        }
        


        //       out7<<"Rmax"<<" "<<"Ri"<<" "<<"tiempo"<<" "<<"radio"<<" "<<"velocidad"<<" "<<"aceleracion"<<" "<<"temperatura"<<" "<<
        //       "pg"<<" "<<"nH2"<<" "<<"nH"<<" "<<"nO"<<" "<<"nO2"<<" "<<"nOH"<<" "<<"nH2O"<<" "<<"nH2O2"<<" "<<
        //       "nHO2"<<" "<<"R0"<<endl;

        /*
        if(y[3] < y3old){
         out7<<setprecision(12)<<Ri<<" "<<R0i<<" "<<xold<<" "<<y[1]<<" "<<y[2]<<" "<<dydx[2]<<" "<<y[3]<<" "<<pg<<" "<<
         y[Nvar2+1]<<" "<<y[Nvar2+2]<<" "<<
         y[Nvar2+3]<<" "<<y[Nvar2+4]<<" "<<y[Nvar2+5]<<" "<<y[Nvar2+6]<<" "<<
         y[Nvar2+7]<<" "<<y[Nvar2+8]<<" "<<
         y[Nvar2+9]<<" "<<y[Nvar2+10]<<" "<<y[Nvar2+11]<<" "<<y[Nvar2+12]<<" "<<
         y[Nvar2+13]<<" "<<y[Nvar2+14]<<" "<<
         y[Nvar2+15]<<" "<<y[Nvar2+16]<<" "<<y[Nvar2+17]<<" "<<
         y[Nvar2+18]<<" "<<y[Nvar2+19]<<" "<<endl;
         y3old=0.0;
        }
        else
          y3old=y[3];
*/

        if(modelo == 1)
            qpp=k*(TB-y[3])/n/landa+mp*L+mp/Na*Cvh2o*(TB-y[5]);

        if(modelo == 2)
            qpp=k*(Tinf-y[3])/lth+mp*L+mp/Na*Cvh2o*(TB-y[5]);

        if(modelo == 3){
            j=NCh;
            qpp=0.0;

            while(j>=0){
                DPTCh=DerPCheb(1,2*j);
                qpp=qpp+y[6+j]/y[1]*DPTCh;
                j=j-1;
            }

            qpp=qpp+mp*L+mp/Na*Cvh2o*(TB-y[5]);
        }

        if(modelo == 4){
            j=NCh;
            qpp=0.0;

            while(j>=2){
                DPTCh=DerPCheb(1,2*j);
                qpp=qpp+y[6+j]/y[1]*DPTCh;
                j=j-1;
            }

            qpp += k*(Tinf-y[3])/lth+mp*L+mp/Na*Cvh2o*(TB-y[5]);

        }

        if((nsal_counter%1000) == 0){
            cout << (double) xold*1e6 << " "
                 << (double) y[1] << " "
                 << (double) y[3] << " "
                 << (double) y[Nvar2+17] << endl;
        }

        nsal_counter++;

        derivada(x,y,TB,mp,k,colpoints,(const dbl_t**)Q,(const dbl_t**)R,dydx);

        //cout << "[" << x << "-->";
        rkqc(y,dydx,&x,htry,eps,yscal,&hdid,&hnext,TB,mp,k,colpoints,(const dbl_t**)Q,(const dbl_t**)R,yout);
        //cout << x << "]";

        htry=hnext;

        for(i=1;i<Nvar;i++)
            y[i]=yout[i];

        for(i=1;i<6;i++)
            yscal[i]=y[i]+hdid*yscal[i];

        for(i=6;i<Nvar;i++)
            yscal[i]=(fabs(y[i])+hdid*fabs(yscal[i]));

        for(i=0;i<Nvar;i++){
            if(y[i]==0)
                yscal[i]=1000000000.0;
        }

        // if (iteracion % 1000 == 0)
        //     cout << iteracion << "  " <<  (double) y[24]<< "  " <<  (double)y[23] << endl;

        iteracion++;
    } //fin del while***************************


    delete[] y;
    delete[] yout;
    delete[] yscal;
    delete[] dydx;
    delete vv;
    delete Q;
    delete R;
    delete[] colpoints;
    delete[] aux;
    delete[] Pl;
    delete Ch;
    delete[] Tiempo;
    delete[] Ann;
    delete[] Bnn;
    delete[] Radio;
    delete[] Masa;
    delete[] k1;
    delete[] k2;

    if(iespectro==6)
        out1 << setprecision(12)
             <<  (double) fluencia << endl;

    if(iespectro==6){
        for(i=0;i<=int(lambdapuntos);i++)
            out3 << setprecision(12)
                 <<  (double) ((lambdainicial+i*(lambdafinal-lambdainicial)/lambdapuntos)*1.0e-6) << " "
                 <<  (double) electra[i] << endl;
    }

    if(iespectro==6)
        out5 <<  (double) fotones << endl;

    cout << "termine" << endl;

    out1.close();
    out2.close();
    out3.close();
    out4.close();
    out5.close();
    out6.close();
    out7.close();

    out8 << Tmax_reached << std::endl;
    out8.close();

    out9.close();

} //fin del main


