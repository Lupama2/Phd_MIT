
from lib_phd_bo_puente.functions.fun_evolution import evolution
from lib_phd_bo_puente.functions.fun_temperature import identify_T_max


def optimization_temperature(folder_origin, folder_temp, folder_map, control_parameters, folder_destino = None):
    '''
    Este código evoluciona la burbuja de cavitación. Retorna la temperatura

    folder_temp: folder donde se guardarán las simulacones. Puede hacerse una folder por cada experimento
    '''
    folder_destino = evolution(folder_origin, folder_temp, folder_map, control_parameters, folder_destino)

    T_max = identify_T_max(folder_destino)

    return T_max