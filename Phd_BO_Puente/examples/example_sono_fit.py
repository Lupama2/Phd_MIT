# conda activate Phd-BO-Cav-Sophisticated
# python -m examples.example_sono_fit

import examples.access_path

from lib_phd_bo_puente.functions.fun_evolution import evolution

folder_exec = "lib_phd_bo_puente/puente_original/build"
file_map = "data/inputs/variable_map.json"


#####################################
# Definición de parámetros de control
#####################################

#Fit-parameters
R_0 = 8e-6
Amp = 1.35*101325
N_Ar_0 = 2*1e10




#Non-fit paramters
V_R_0 = 0.
freq = 31.68e3
tfin = 130e-6


N_cycles = int(tfin*freq)

Amp_list = [Amp]*N_cycles
f_list = [freq]*N_cycles

#El último ciclo pongo amplitud cero
Amp_list[-1] = 0.

control_parameters = {
"Vi": V_R_0,
"Ri": R_0,
"Amp_list": Amp_list,
"f_list": f_list,
"nh2o0": 0,
"nar0": N_Ar_0,
"nh20": 1.,
"no20": 1.,
"rol": 1778.6,
"mu": 0.015,
"cl": 1473.0,
"cpl": 1829.282,
"sigma": 0.0712,
"pvap0": 100.0,
"tfin": tfin,
"nsal_interval": 10
}


folder_destino = "data/outputs/examples/sono_fit" + str(R_0*1e6) + "um_" + str(Amp/101325) + "atm_" + str(N_Ar_0/1e10) + "Ar_fit" + "/"

#Save parameters
import json
parameters_file = folder_destino + r"puente_control_parameters.json"
#Creo la folder_destino si no está creada
import os
if not os.path.exists(folder_destino):
    os.makedirs(folder_destino)
    
with open(parameters_file, 'w') as f:
    json.dump(control_parameters, f, indent=4)

#####################################
#Evolución
#####################################

folder_destino = evolution(folder_exec, parameters_file, folder_destino)

from lib_phd_bo_puente.functions.fun_temperature import identify_T_max

T_max = identify_T_max(folder_destino)
print("Temperatura máxima alcanzada: ", T_max)


###################################
# GRÁFICOS
###################################

#Cargo R(t) de la simulación
file_data = folder_destino + r"res6.dat"

import numpy as np
import matplotlib.pyplot as plt
#Cargo file res6.dat. La primer fila hace referencia a los nombres de las variables
data_raw = np.loadtxt(file_data, skiprows=1)
#Cargo el nombre de las variables
with open(file_data) as f:
    variables = f.readline().split()

#Creo un diccionario con los datos
data = {}
for i in range(len(variables)):
    data[variables[i]] = data_raw[:,i]

fig, ax = plt.subplots(1,1)

t_sim_to_plot = data['tiempo']*1e6
r_sim_to_plot = data['radio']/np.max(data['radio'])

ax.plot(t_sim_to_plot, r_sim_to_plot, label = 'R(t) simulation', linewidth = 2, color = "tab:blue")
ax.set_ylabel(r'$R [\mu m]$')
ax.set_xlabel(r'$t [\mu s]$')
ax.legend()
ax.set_xlim(tfin*1e6  - tfin%(1/freq)*1e6 - 3/freq*1e6, tfin*1e6 - tfin%(1/freq)*1e6 - 1/freq*1e6)

#Cargo R(t) experimental
file_experimental = "data/inputs/exp_I.csv"
data_exp_raw = np.loadtxt(file_experimental, skiprows=1, delimiter=',')
time_exp = (data_exp_raw[:,0] - data_exp_raw[0,0])
print("Tiempo cero: ", time_exp[0])
R_exp = np.sqrt(data_exp_raw[:,1])
#Los nan values los convierto a 0
R_exp = np.nan_to_num(R_exp)

#Calculo el delay de modo que los valores máximos de R(t) experimental y simulado coincidan. Para esto, calculo el tiempo en el que se alcanza el máximo de R(t) experimental y simulado, y calculo la diferencia entre ambos tiempos. Esa diferencia es el delay que tengo que aplicar a los datos experimentales para que coincidan con los datos simulados.
time_max_exp = time_exp[np.argmax(R_exp)]
time_max_sim = data['tiempo'][np.argmax(data['radio'])]
plot_delay = time_max_sim - time_max_exp - 1e-6
print("Delay aplicado a los datos experimentales: ", plot_delay*1e6, " us")

t_exp_to_plot = (time_exp + plot_delay)*1e6
r_exp_to_plot = R_exp/np.max(R_exp)*1.05
ax.plot(t_exp_to_plot, r_exp_to_plot, label = 'R(t) experimental', color = "black", alpha = 0.5, linewidth = 1)
ax.set_ylabel(r'$R [\mu m]$')
ax.set_xlabel(r'$t [\mu s]$')
ax.legend()

plt.tight_layout()
# plt.show()
#Guardo la figura
file_figure_name = folder_destino + r"sono_fit" + str(R_0*1e6) + "um_" + str(Amp/101325) + "atm_" + str(N_Ar_0/1e10) + "Ar_fit.png"
plt.savefig(file_figure_name, dpi=300)


#Evalúo el rendimiento del fiteo

#Restrinjo el análisis al último colapso, el cual ocurre entre
#(tfin*1e6  - tfin%(1/freq)*1e6 - 2/freq*1e6, tfin*1e6 - tfin%(1/freq)*1e6 - 1/freq*1e6)
t_sim_to_fit = t_sim_to_plot[(t_sim_to_plot > tfin*1e6  - tfin%(1/freq)*1e6 - 2/freq*1e6) & (t_sim_to_plot < tfin*1e6 - tfin%(1/freq)*1e6 - 1/freq*1e6)]
r_sim_to_fit = r_sim_to_plot[(t_sim_to_plot > tfin*1e6  - tfin%(1/freq)*1e6 - 2/freq*1e6) & (t_sim_to_plot < tfin*1e6 - tfin%(1/freq)*1e6 - 1/freq*1e6)]

t_exp_to_fit = t_exp_to_plot[(t_exp_to_plot > tfin*1e6  - tfin%(1/freq)*1e6 - 3/freq*1e6) & (t_exp_to_plot < tfin*1e6 - tfin%(1/freq)*1e6 - 2/freq*1e6)]
r_exp_to_fit = r_exp_to_plot[(t_exp_to_plot > tfin*1e6  - tfin%(1/freq)*1e6 - 3/freq*1e6) & (t_exp_to_plot < tfin*1e6 - tfin%(1/freq)*1e6 - 2/freq*1e6)]

t_sim_to_fit = t_sim_to_fit - t_sim_to_fit[0]
t_exp_to_fit = t_exp_to_fit - t_exp_to_fit[0]


#Determino
#1. El primer colapso ocurre en t = 19.45
t_colapso1 = 19.45
#2. El segundo colapso en t = 21.55
t_colapso2 = 21.55
#3. El valor medio experimental desde 21.55 en adelante es 0.27
R_mean_exp_after_colapso2 = 0.27



#Hago un nuevo gráfico exp + sim
fig, ax = plt.subplots(1,1)
plt.plot(t_sim_to_fit, r_sim_to_fit, label = 'R(t) simulation', linewidth = 2, color = "tab:blue")
plt.plot(t_exp_to_fit, r_exp_to_fit, label = 'R(t) experimental', color = "black", alpha = 0.5, linewidth = 1)

#Línea vertical en los tiempos de colapso
plt.axvline(x=19.45, color='red', linestyle='--', label='Colapso 1')
plt.axvline(x=21.55, color='green', linestyle='--', label='Colapso 2')

#Grafico una línea horizontal como el valor medio experimental desde 21.55 en adelante
plt.axhline(y=np.mean(r_exp_to_fit[t_exp_to_fit > 21.55]), color='orange', linestyle='--', label='Valor medio experimental')
print("Valor medio experimental desde 21.55 en adelante: ", np.mean(r_exp_to_fit[t_exp_to_fit > 21.55]))

#Busco los peaks del colapso de R(t) simulado
from scipy.signal import find_peaks
peaks_sim, _ = find_peaks(r_sim_to_fit, height=0.1)
print("Peaks del colapso de R(t) simulado: ", t_sim_to_fit[peaks_sim])

#Grafico los peaks del colapso de R(t) simulado
plt.plot(t_sim_to_fit[peaks_sim], r_sim_to_fit[peaks_sim], 'x', color='purple', label='Peaks colapso simulado')

plt.show()
plt.savefig(folder_destino + r"sono_fit_zoom.png", dpi=300)



