import examples.access_path

from lib_phd_bo_puente.functions.fun_evolution import evolution

folder_exec = "lib_phd_bo_puente/puente_original/build"
file_map = "data/inputs/variable_map.json"
folder_destino = "data/outputs/examples/"

#####################################
# Definición de parámetros de control
#####################################


control_parameters = {
"Vi": 0,
"Ri": 3e-6,
"Amp_1": 0.,
"f_1": 200e3,
"Amp_list": [0., 1.5*1e5, 1.*1e5, 0.5*1e5],
"f_list": [50e3, 30e3, 60e3, 30e3],
"nh2o0": 0,
"nar0": 1e10,
"nh20": 1.,
"no20": 1.,
"tfin": 200e-6
}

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

folder_destino = evolution(folder_exec, parameters_file, folder_destino, parallel=False, pruning=False)

print("Hola aquí estoy después de la evolución")

from lib_phd_bo_puente.functions.fun_temperature import identify_T_max

T_max = identify_T_max(folder_destino)
print("Temperatura máxima alcanzada: ", T_max)