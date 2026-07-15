#include <math.h>
#include "variables.h"
#include "json.hpp"
#include <map>
#include <string>
#include <fstream>
#include <iostream>
#include <vector>
using json = nlohmann::json;


dbl_t eps,stop,step,hmin,t0,tfin;
dbl_t Rg,Na,sigma,mu,rol,n,Pinf,cl,K,ap,alfae,Tinf, T_bc_i, T_li_i,Rv,alfaM,epsilon,sigmap,e0,L,cpl,kl,alfa,P0,Patm, pi;
dbl_t Amp2,frec2,w2,fi2;
dbl_t Amp_1,f_1,fi_1, Amp_2,f_2,fi_2, Amp_3,f_3,fi_3;
std::vector<dbl_t> Amp_list;
std::vector<dbl_t> f_list;
dbl_t sigma_delta, Amp_delta_1,fi_delta_1, Amp_delta_2,fi_delta_2, Amp_delta_3,fi_delta_3, Amp_delta_4,fi_delta_4, Amp_delta_5,fi_delta_5;
dbl_t a_h2o,a_Ar,b_h2o,b_Ar,a_Arh2o,b_Arh2o;
dbl_t Cvh2o,CvAr,CvO2,CvN2;
dbl_t a1,a2,a3,a4;
dbl_t Mh2o,MAr,MO2,MN2,MH2,MH,MO,MOH,MN,MNH,MNH2,MNH3,MN2H,MNO,MNO2,MN2O,MHNO;
dbl_t k1H2,k1H,k1O,k1O2,k1OH,k1h2o,k1N,k1NH,k1NH2,k1NH3,k1N2H,k1NO,k1NO2,k1N2O,k1HNO,k1N2,k1Ar;
dbl_t k2H2,k2H,k2O,k2O2,k2OH,k2h2o,k2N,k2NH,k2NH2,k2NH3,k2N2H,k2NO,k2NO2,k2N2O,k2HNO,k2N2,k2Ar;
int N,NumEsp;
dbl_t Vi,Rh2o,Ri,R0i;
dbl_t Tmin, Tmax,T0;
dbl_t mpmin, mpmax;
dbl_t Cmin,Cmax;
dbl_t ngas0,nh2o0,nh20,nh0,no0,no20,noh0,nn0,nnh0,nnh20,nnh30,nn2h0,nno0,nno20,nn2o0,nhno0,nn20,nar0,nh2o20,nho20;
dbl_t nt0Ar,RAr;
dbl_t Dif,DN2,DO2,DAr,C0N2,C0O2,C0Ar;
int tcal;
int rapidez, yndisoc,yndif;
dbl_t beta_coef, pvap0;
int modelo;
int NCh,NCh2,NCh3;
int Nint;
int Npoints,Nvar;
int Nsalida;
dbl_t nsal_interval;
dbl_t gama;
int numciclos;
dbl_t Ab1,Ab2,Ab3,Ab4,Ab5,Ab6,Cb1,Cb2,Cb3,Cb4,Cb5,Cb6,betab1,betab2,betab3,betab4,betab5,betab6;
//int Ndatos,
int NdatosN;
dbl_t tmaxexp,tminexp;
dbl_t Rmax;
int nn;
dbl_t nu;
dbl_t Intensidad,duracion;
ldbl_t hPlanck,clight;
int RayTay,iespectro;
ldbl_t lambdapuntos,TempCorte,CTR,DTR,EION,E2,Z;
dbl_t t1,t2,t5,t6,t15,t16,t33,t34,t39;
dbl_t Ppert,Rpert,Vpert;



void parametros(){

    //Universal Constants
    Rg=8.31451135945; //constante de los gases [J/gmol K]
    Na=6.0221367E23; //Numero de Avogadro [#/mol]
    K= 1.38065805307E-23; //constante de Boltzmann []
    pi=3.141592653589;

    //constantes
    n=5.0; //constante [1] Yasui
    ap=0.827; //constante [1] Yasui
    sigmap=0.4e-18; //[] Yasui
    //    e0=1.0e-3; //[] no usadoen ningun lado


    /*Liquid properties(agua) */
    rol=998.00399; //densidad del liquido [kg/m3]
    mu=0.000959;  //viscosidad [Pa s]
    cl=1480.0; //velocidad del sonido del liquido [m/s]
    cpl=4181.0;//calor especifico del liquido [J/kg K]
    //    kl=0.606;//conductividad termica del agua [W/m K] NO USADO
    sigma=0.0727;  //tension superficial [J/m2]
    // alfa=kl/cpl/rol; //Pablo: No usado en el codigo

    // T0=293.15; //Initial temperature [K]. Pablo: Se usa en el cálculo de nAr. No se usa en ningún lado en esta nueva versión del código 16/06/2025
    Tinf=293.15; //Liquid temperature far from bubble [K]
    P0=1.013e5; //Pablo: Se usa en el cálculo de nAr
    Pinf=0.925E5;  //presion en el infinito [Pa]
    // Patm=1.013e5; //Pablo: No usado
    pvap0=2313.331961164491;//133.322*exp(18.3036-3816.44/(T0-46.13));

    //SL Parameters
    Intensidad=0.; //Potencia. Pablo: De qué pulso?
    duracion=2.0e-8; //Duracion del pulso. Pablo: De qué pulso?

    //////////////////////////////////////
    // ONDAS ACÚSTICAS
    //////////////////////////////////////

    // SINUSOIDALES
    // [1]
    Amp_1=0.0e5;  //amplitud de la onda acustica [Pa]. Pablo: Se usa en el cálculo de ps
    f_1=28300.0; //frecuencia de la onda acustica
    fi_1=3.14159; //fase de la onda [rad]. Pablo: Se usa en el cálculo de ps
    
    // [2]
    Amp_2=0.e0; //amplitud de la onda acustica [Pa] nro 2
    f_2=28300.0; //frecuencia de la onda acustica nro 2
    fi_2=3.14159; //fase de la onda nro 2 [rad]

    // [3]
    Amp_3=0.e5; //amplitud de la onda acustica [Pa] nro 3
    f_3=28300.0; //frecuencia de la onda acustica nro 3 
    fi_3=3.14159; //fase de la onda nro 3 [rad]

    Amp_list = {Amp_1, Amp_2, Amp_3};
    f_list = {f_1, f_2, f_3};




    // Amp2=0.0*20./250.0*Amp; //Pablo: No usado
    // frec2=11.0*f; //Pablo: No usado
    // w2=2.0*3.14159*frec2; //Pablo: No usado
    // fi2=3.14159; //Pablo: No usado




    //D2O. Vapor Properties
    a_h2o=0.5583; //constante de Van der Waals del agua [m6 Pa/mol]
    b_h2o=3.0877e-5; //constante de Van der Waals del agua [m3/mol]
    Mh2o=0.020; //masa molar del gas [kg/gmol]
    Cvh2o=3.0*Rg; //calor especifico a volumen constante del vapor de agua
    k1h2o=-0.02028; //constantes de la conductividad del vapor [W/m K]
    k2h2o=1.15006e-4;
    Rv=Rg/Mh2o; //constante de los gases para el vapor de agua [J/kg K]
    beta_coef=1.0;




    //Gas Properties - Argon
    a_Ar=0.1345; //constante de Van der Waals del argon []
    b_Ar=3.219e-5;//constante de Van der Waals del argon []
    MAr=0.03942; //masa molar del argon [kg/gmol]
    CvAr=3.0/2.0*Rg; //heat capacity at constant volume gas[J/kg K]
    k1Ar=0.009; //constantes de la conductividad del gas [W/m K]
    k2Ar=3.2e-5;
    gama=Rg/(3.0*Rg)+1.0;


    //Gas Properties - Oxigeno
    //a_Ar=0.136; //constante de Van der Waals del argon []
    //b_Ar=3.183e-5;//constante de Van der Waals del argon []
    MO2=0.032; //masa molar del argon [kg/gmol]
    CvO2=3.0/2.0*Rg; //heat capacity at constant volume gas[J/kg K]
    k1O2=0.009; //constantes de la conductividad del gas [W/m K]
    k2O2=3.2e-5;

    //Gas Properties - Nitrogeno
    //a_Ar=0.139; //constante de Van der Waals del argon []
    //b_Ar=3.913e-5;//constante de Van der Waals del argon []
    MN2=0.028; //masa molar del argon [kg/gmol]
    CvN2=5.0/2.0*Rg; //heat capacity at constant volume gas[J/kg K]
    k1N2=669e-5; //constantes de la conductividad del gas [W/m K]
    k2N2=6.24357e-5;

    //Liquid-Vapor properties
    L=2066700.0;// D2O calor latente de vaporizacion [J/kg]
    alfae=1.0; //coeficiente de acomodacion termico [1]
    alfaM=0.1; //[1]//coeficiente de acomodacion


    //Temporal integration control
    eps=1.0e-7;//error
    step=1.0e-11; //Time step [s]
    hmin=1.0e-16; //el paso minimo que debe tener en cuenta
    // numciclos=1; //numero de ciclos que calcula NO USADO
    epsilon=1.0e-6; //Convergence criterion para las cantidades que se calculan con el metodo de biseccion[1]
    N=100; // cantidad de pasos utilizados para integrar la funcion error (ERF())
    tfin=700.0e-6; //cuanto tiempo calcula
    nsal_interval = 40; // cada cuántos pasos guardo en res6.dat/out9

    //Initial conditions (t=0)
    Ri=450.e-6; //radio maximo que adquiere
    Vi=0.0; //velocidad inicial [m/s]
    // R0i=24.080e-6; //radio de gases no condensables iniciales (O2 H2). No se usa en ningún lado en la versión del código 16/06/2025

    nh2o0=2.18166512282e+14;
    // nh2o0=Na*pvap0*(4.0/3.0*pi*Ri*Ri*Ri)/Rg/(Tinf); //beta_coef*Na*pvap0*(4.0/3.0*3.14159*pow(Rprueba,3.0))/Rg/T0;
    nar0=1463831591745;
    // nar0=Na*P0*4.0/3.0*3.14159*pow(R0i,3.0)/Rg/T0;


    nh20=975887727830;
    nh0=0.0;
    no0=0.0;
    no20=487943863915;
    noh0=0.0;
    nn0=0.0;
    nnh0=0.0;
    nnh20=0.0;
    nnh30=0.0;
    nn2h0=0.0;
    nno0=0.0;
    nno20=0.0;
    nn2o0=0.0;
    nhno0=0.0;
    nn20=0.0;
    nh2o20=0.0;
    nho20=0.0;










    //Limits
    Tmin=200.0; //Minimum temperature para el calculo de biseccion [K]
    Tmax=20000.0; //Maximum temperature para el calculo de biseccion [K]
    mpmin=-5.5e4; //Minimum mp para el calculo de biseccion [kg/m2 s]
    mpmax=5.5e4; //Maximum mp para el calculo de biseccion [kg/m2 s]
    Cmin=0.0;
    Cmax=4.0;
    Rmax=1.0e-6;


    //coeficientes de difusion
    // Dif=2.39e-5; //dentro de la burbuja-vapor (h20) en gas (ar y demas) NO USADO
    // DN2=2.6e-9;  //no usado
    // DO2=2.4e-9;  //no usado
    // DAr=2.5e-9;  //Ar en H2O a 25 grados C. Pablo: No usado


    //concentraciones de saturacion a p0 y t0
    // C0N2=0.0; // NO USADO
    // C0O2=0.0; // NO USADO
    // //C0H2=0.0; // NO USADO
    // C0Ar=0.061; //BUSCAR CONCENTRACION DE SATURACION DE ARGON EN MEZCLA DE SULFURICO NO USADO


    //constantes de disociacion para el oxigeno y el nitrogeno
    // Ab1=1.8125e12; //no usado
    // Ab2=1.0695e13; //no usado
    // Ab3=3.3917e12; //no usado
    // Ab4=1.9024e11; //no usado
    // Ab5=0.0e11;  //no usado
    // Ab6=4.8027e11; //no usado
    // Cb1=59419.3; //no usado
    // Cb2=59419.3; //no usado
    // Cb3=59419.3; //no usado
    // Cb4=89000.0; //no usado
    // Cb5=89000.0; //no usado
    // Cb6=89000.0; //no usado
    // betab1=-1.0; //no usado
    // betab2=-1.0; //no usado
    // betab3=-1.0; //no usado
    // betab4=-0.5; //no usado
    // betab5=-0.5; //no usado
    // betab6=-0.5; //no usado


    //switches del modelo

    tcal=1; //switch utilizado para poner o sacar transferencia de calor.
    // Si es Cero no hay, otro numero y hay TC
    rapidez=1; //switch utilizado para tomar a Gama como una funcion de mp, o como constante igual
    //a uno. Si es 1 es rapido, otro numero y es lento
    modelo=2;  //if modelo = 1 -> Yasui, modelo = 2 -> Toegel
    //if modelo = 3 -> Hao-Prosperetti, modelo = 4 -> Hibrido entre H-P y Toegel
    yndisoc=1;
    yndif=1;


    //Numeros
    NCh = -1;        //Cantidad de Polinomios de Chebyshev. Para usar los modelos de Yasui y Toegel se debe poner NCh=-1.
    NCh2 = NCh+1;    //cantidad de terminos totales (+1 porque esta el termino cero)
    NCh3 = NCh+6+1;  //cantidad de variables a calcular (las usuales + los polinomios de Chebyshev)
    NumEsp = 19;     //Numero de especies totales
    Nvar = NCh3 + NumEsp + 2;


    //Inestabilidades
    nn=2; //orden de inestabilidad de SI
    Ppert=1.0; //Amplitud de deformacion (Chinos)
    // Rpert=0.0; //no usada
    // Vpert=0.0; //no usada

    //Masas Molares D2O
    MH2=0.004;
    MH=0.002;
    MO=0.016;
    MOH=0.018;
    MN=0.014;
    MNH=0.015;
    MNH2=0.016;
    MNH3=0.017;
    MN2H=0.029;
    MNO=0.03;
    MNO2=0.046;
    MN2O=0.044;
    MHNO=0.031;

    //conductividades
    k1H2=k1O2; //ordenadas al origen
    k1H=k1O2;
    k1O=k1O2;
    k1OH=k1O2;
    k1N=k1O2;
    k1NH=k1O2;
    k1NH2=k1O2;
    k1NH3=k1O2;
    k1N2H=k1O2;
    k1NO=k1O2;
    k1NO2=k1O2;
    k1N2O=k1O2;
    k1HNO=k1O2;
    //k1O2=k1O2; ????

    k2H2=k2O2; //pendientes (respecto de la temperatura: k1i+k2i*T)
    k2H=k2O2;
    k2O=k2O2;
    k2OH=k2O2;
    k2N=k2O2;
    k2NH=k2O2;
    k2NH2=k2O2;
    k2NH3=k2O2;
    k2N2H=k2O2;
    k2NO=k2O2;
    k2NO2=k2O2;
    k2N2O=k2O2;
    k2HNO=k2O2;

    //Valores relacionados con el espectro
    iespectro=6;
    TempCorte=1.;
    lambdapuntos=60.0;
    Z=1;
    //aAr=0.106e-9; %effective atomic diameter Ar (covalente)
    //aH=0.031e-9; %effective atomic diameter H (covalente)

    //DTR=-0.6e-20*pow((0.031e-9/0.106e-9),2);
    //CTR=1.6e-20/1.6e-19*pow((0.031e-9/0.106e-9),2);

    DTR=-0.6e-20;
    CTR=1.6e-20/1.6e-19;
    hPlanck=6.626e-34;
    clight=2.998e8;
    EION=23.8*1.6e-19;
    E2=19.75*1.6e-19;
    //   EION=13.59843449*1.6e-19;
    //   E2=10.19880606*1.6e-19;

    //Parametros de disociacion
    t1=1.0;
    t2=1.0;
    t5=1.0;
    t6=1.0;
    t15=-1.0;
    t16=1.0;
    t33=-1.0;
    t34=-1.0;
    t39=1.0;


}



void parametros_from_json(const std::string &json_file) {
    std::ifstream f(json_file);
    if (!f.is_open()) {
        std::cerr << "⚠️ No pude abrir " << json_file << ", uso valores por defecto\n";
        return;
    }

    json config;
    f >> config;

    // Mapa clave → puntero a variable global (dbl_t)
    static std::map<std::string, dbl_t*> param_map = {
    {"Amp_1", &Amp_1},
    {"f_1", &f_1},
    {"fi_1", &fi_1},
    {"Amp_2", &Amp_2},
    {"f_2", &f_2},
    {"fi_2", &fi_2},
    {"Amp_3", &Amp_3},
    {"f_3", &f_3},
    {"fi_3", &fi_3},
    {"sigma_delta", &sigma_delta},
    {"Amp_delta_1", &Amp_delta_1},
    {"fi_delta_1", &fi_delta_1},
    {"Amp_delta_2", &Amp_delta_2},
    {"fi_delta_2", &fi_delta_2},
    {"Amp_delta_3", &Amp_delta_3},
    {"fi_delta_3", &fi_delta_3},
    {"Amp_delta_4", &Amp_delta_4},
    {"fi_delta_4", &fi_delta_4},
    {"Amp_delta_5", &Amp_delta_5},
    {"fi_delta_5", &fi_delta_5},
    {"Vi", &Vi},
    {"Ri", &Ri},
    {"nh2o0", &nh2o0},
    {"nar0", &nar0},
    {"nh20", &nh20},
    {"no20", &no20},
    {"a_Ar", &a_Ar},
    {"b_Ar", &b_Ar},
    {"MAr", &MAr},
    {"rol", &rol},
    {"Pinf", &Pinf},
    {"cl", &cl},
    {"cpl", &cpl},
    {"sigma", &sigma},
    {"mu", &mu},
    {"Tinf", &Tinf},
    {"pvap0", &pvap0},
    {"L", &L},
    {"T_bc_i", &T_bc_i},
    {"T_li_i", &T_li_i},
    {"tfin", &tfin},
    {"nh0", &nh0},
    {"no0", &no0},
    {"noh0", &noh0},
    {"nn0", &nn0},
    {"nnh0", &nnh0},
    {"nnh20", &nnh20},
    {"nnh30", &nnh30},
    {"nn2h0", &nn2h0},
    {"nno0", &nno0},
    {"nno20", &nno20},
    {"nn2o0", &nn2o0},
    {"nhno0", &nhno0},
    {"nn20", &nn20},
    {"nh2o20", &nh2o20},
    {"nho20", &nho20},
    {"nsal_interval", &nsal_interval}
        // ⚠️ agregar aquí todas las que quieras exponer al JSON
    };

    // Mapa clave → puntero a variable global (int)
    static std::map<std::string, int*> int_param_map = {
        {"rapidez", &rapidez}
    };

    for (auto& [key, value] : config.items()) {
        if (key == "Amp_list" || key == "f_list") {
            continue; // se maneja mas abajo
        }
        auto it_dbl = param_map.find(key);
        if (it_dbl != param_map.end()) {
            *(it_dbl->second) = value.get<dbl_t>();
            std::cout << "Sobrescribi " << key << " = " << *(it_dbl->second) << " desde JSON\n";
            continue;
        }

        auto it_int = int_param_map.find(key);
        if (it_int != int_param_map.end()) {
            if (!value.is_number()) {
                std::cerr << "Clave '" << key << "' debe ser numerica, ignorada\n";
                continue;
            }
            *(it_int->second) = static_cast<int>(value.get<dbl_t>());
            std::cout << "Sobrescribi " << key << " = " << *(it_int->second) << " desde JSON\n";
            continue;
        }

        std::cerr << "Clave '" << key << "' no reconocida, ignorada\n";
    }

    // Actualizo la lista de amplitudes/frecuencias con lo que haya quedado cargado
    Amp_list = {Amp_1, Amp_2, Amp_3};
    f_list = {f_1, f_2, f_3};

    // Si el JSON trae Amp_list, la uso y sincronizo los primeros Amp_i para mantener compatibilidad
    if (config.contains("Amp_list")) {
        const auto &amp_cfg = config["Amp_list"];
        if (!amp_cfg.is_array()) {
            std::cerr << "Clave 'Amp_list' debe ser una lista, ignorada\n";
        } else {
            Amp_list.clear();
            for (const auto &v : amp_cfg) {
                Amp_list.push_back(v.get<dbl_t>());
            }
            if (!Amp_list.empty()) {
                Amp_1 = Amp_list[0];
                if (Amp_list.size() > 1) Amp_2 = Amp_list[1];
                if (Amp_list.size() > 2) Amp_3 = Amp_list[2];
            }
            std::cout << "Sobrescribi Amp_list (n=" << Amp_list.size() << ") desde JSON\n";
        }
    }

    // Si el JSON trae f_list, la uso y sincronizo los primeros f_i para mantener compatibilidad
    if (config.contains("f_list")) {
        const auto &f_cfg = config["f_list"];
        if (!f_cfg.is_array()) {
            std::cerr << "Clave 'f_list' debe ser una lista, ignorada\n";
        } else {
            f_list.clear();
            for (const auto &v : f_cfg) {
                f_list.push_back(v.get<dbl_t>());
            }
            if (!f_list.empty()) {
                f_1 = f_list[0];
                if (f_list.size() > 1) f_2 = f_list[1];
                if (f_list.size() > 2) f_3 = f_list[2];
            }
            std::cout << "Sobrescribi f_list (n=" << f_list.size() << ") desde JSON\n";
        }
    }
    

    //Computed Values
    nu=mu/rol;
    T_bc_i = Tinf; // Inicializacion de la temperatura
    T_li_i = Tinf; //Temperatura de la pared de la burbuja en la cara externa
    a_Arh2o=sqrt(a_Ar*a_h2o); //VW gas-vapor
    b_Arh2o=pow(0.5*(pow(b_Ar,1.0/3.0)+pow(b_h2o,1.0/3.0)),3.0); //VW gas-vapor

}
