import access_path

from lib_phd_bo_puente.functions.fun_evolution import evolution


folder_temp = r"..\\data\\outputs\\temp"
folder_origen = r"..\\lib_phd_bo_puente\\puente_original"
file_map = r"..\\data\\inputs\\variable_map.json"
folder_destino = r"..\\data\\outputs\\temp\\charla_de_avance"

#####################################
# Definición de parámetros de control
#####################################

# gas = "He"

control_parameters = {
"v_R_0": 20069.036657574437*1e-2,
"R_0": 0.004884318437641185*1e-2,
"N_H2O_0": 200*1e8,
"N_Ar_0": 0,
"N_H2_0": 1.,
"N_O2_0": 1.,
"tfin": 200e-6
}


#####################################
# Construcción de control_parameters
#####################################

#Añado a control_parameters los parámetros de gas_properties.json que corresponden al has
# import json
# with open(r"..\\data\\inputs\\gas_properties.json") as f:
#     gas_properties = json.load(f)

# print(gas_properties[gas])

# for key in gas_properties[gas]:
#     control_parameters[key] = gas_properties[gas][key]


#####################################
#Evolución
#####################################

folder_destino = evolution(folder_origen, folder_temp, file_map, control_parameters, folder_destino)

from lib_phd_bo_puente.functions.fun_temperature import identify_T_max

T_max = identify_T_max(folder_destino)
print("Temperatura máxima alcanzada: ", T_max)


