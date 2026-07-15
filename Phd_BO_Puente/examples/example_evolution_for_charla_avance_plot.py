


# name = r"sim_best_laser_bo\\sim_0"
name = r"sim_5"


folder_temp = r"..\\data\\outputs\\temp"
folder_origen = r"..\\lib_phd_bo_puente\\puente_original"
file_map = r"..\\data\\inputs\\variable_map.json"
folder_destino = r"..\\data\\outputs\\temp\\charla_de_avance"


################################################
# PLOT
################################################

factor_s_to_mus = 1e6 #multiply this factor to convert time from seconds to microseconds

import numpy as np
import matplotlib.pyplot as plt

def plot_summarize_for_charla_avance(file_data, file_figure_name = 'evolution_summarize.png', title = None):
                    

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

    fig, ax = plt.subplots(3,1, sharex = True, figsize = (9,5))

    if title != None:
        fig.suptitle(title)


    ax[0].plot(data['tiempo']*factor_s_to_mus, data['radio']*1e6, label = 'r(t)')
    ax[0].set_ylabel(r'$R [\mu m]$')

    #Grafico temperatura "temperatura" y presion "pg" en función del tiempo

    ax[1].plot(data['tiempo']*factor_s_to_mus, data['temperatura'], label = 'T(t)')
    ax[1].set_ylabel('T [K]')

    factor_Pa_to_atm = 9.86923e-6
    ax[2].plot(data['tiempo']*factor_s_to_mus, data['pg']*factor_Pa_to_atm, label = 'p_g(t)')
    ax[2].set_ylabel(r'$p_g$ [atm]')
    ax[2].set_yscale('log')
    #Pongo 3 ticks
    ax[2].set_yticks([1e0, 1e4])


    ax[2].set_xlabel(r'$t [\mu s]$')

    # plt.show()
    #Aumento tamaño de fuente
    for a in ax:
        a.title.set_fontsize(16)
        a.xaxis.label.set_fontsize(14)
        a.yaxis.label.set_fontsize(14)
        a.tick_params(axis='both', which='major', labelsize=14)


    #Guardo grafico
    fig.savefig(file_figure_name, bbox_inches = 'tight')

    #Cierro para que no ocupe memoria
    plt.close(fig)

    return 


folder_temp_sim = folder_destino + r"\\" + name


file_data = folder_temp_sim + r"\\res6.dat"


plot_summarize_for_charla_avance(file_data, file_figure_name=folder_temp_sim + r"\\charla_avance_evolution_summarize.png")