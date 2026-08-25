
import numpy as np
import matplotlib.pyplot as plt

from lib_phd_bo_puente.functions.fun_pressure import pressure_waves

factor_Pa_to_atm = 1/101325 #mutiply this factor to convert pressure from Pa to atm
factor_s_to_mus = 1e6 #multiply this factor to convert time from seconds to microseconds

def plot_summarize(file_data, file_ps_data, file_figure_name = 'evolution_summarize.png', title = None):
                    

    #Cargo file res6.dat. La primer fila hace referencia a los nombres de las variables
    data_raw = np.loadtxt(file_data, skiprows=1)

    #Cargo el nombre de las variables
    with open(file_data) as f:
        variables = f.readline().split()

    #Creo un diccionario con los datos
    data = {}
    for i in range(len(variables)):
        data[variables[i]] = data_raw[:,i]

    #Grafico radio

    fig, ax = plt.subplots(5,1, sharex = True)

    if title != None:
        fig.suptitle(title)



    ax[0].plot(data['tiempo']*factor_s_to_mus, data['radio']*1e6, label = 'r(t)')
    ax[0].set_ylabel(r'$R [\mu m]$')

    #Grafico temperatura "temperatura" y presion "pg" en función del tiempo

    ax[1].plot(data['tiempo']*factor_s_to_mus, data['temperatura'], label = 'T(t)')
    ax[1].set_ylabel('T [K]')
    #Grafio con un punto la temperatura máxima y añado una leyenda con el valor
    T_max = np.max(data['temperatura'])
    t_T_max = data['tiempo'][np.argmax(data['temperatura'])]
    ax[1].plot(t_T_max*factor_s_to_mus, T_max, 'ro', label = f'T max: {T_max:.2f} K')
    ax[1].legend()

    ax[2].plot(data['tiempo']*factor_s_to_mus, data['pg'], label = 'p_g(t)')
    ax[2].set_ylabel('p_g [Pa]')
    ax[2].set_yscale('log')

    
    #Cargo file res9.dat. La primer fila hace referencia a los nombres de las variables
    data_ps_raw = np.loadtxt(file_ps_data, skiprows=1)

    #Cargo el nombre de las variables
    with open(file_ps_data) as f:
        variables = f.readline().split()

    #Creo un diccionario con los datos
    data_ps = {}
    for i in range(len(variables)):
        data_ps[variables[i]] = data_ps_raw[:,i]
        
    ax[3].plot(data_ps['tiempo']*factor_s_to_mus, data_ps['p_s']*factor_Pa_to_atm, label = 'p_s(t)')
    #Grafico siempre y cuando la amplitud sea distinta de 0

    ax[3].set_ylabel('p_s [atm]')
    # ax[3].set_yscale('log')
    ax[3].legend()



    #Grafico el número de partículas de cada especie (nH2 nH nO nO2 nOH nH2O nN nNH nNH2 nNH3 nN2H nNO nNO2 nN2O nHNO nN2 nArnH2O2 nHO2) en función del tiempo. Uso como label los nombres de las variables

    #Calculo número total de partículas y lo grafico
    ntotal = np.zeros(len(data['tiempo']*factor_s_to_mus))

    for key in data.keys():
        if key != 'tiempo' and key != 'radio' and key != 'velocidad' and key != 'aceleracion' and key != 'temperatura' and key != 'pg' and key != 'rho_gas' and key != 'mp':
            ax[4].plot(data['tiempo']*factor_s_to_mus, data[key], label = key)
            ntotal += data[key]

    ax[4].plot(data['tiempo']*factor_s_to_mus, ntotal, label = 'ntotal', color = 'black', linestyle = '--')
            
    ax[4].set_ylabel('N_i [moleculas]')
    ax[4].set_xlabel(r'$t [\mu s]$')
    #Legenda abajo del gráfico (abajo del eje horizontal y del label del eje) en varias columnas, letra muy chica
    ax[4].legend(loc = 'upper center', bbox_to_anchor = (0.5, -0.6), ncol = 7, fontsize = 'x-small')

    #Escala log
    ax[4].set_yscale('log')
    ax[4].set_ylim(1e-7, 1e17)

    # plt.show()


    #Guardo grafico
    fig.savefig(file_figure_name, bbox_inches = 'tight')

    #Cierro para que no ocupe memoria
    plt.close(fig)

    return 
