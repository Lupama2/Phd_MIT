from lib_phd_bo_puente.utility.fun_process import compile_and_execute, delete_trash_files, compile_and_execute_parallel, compile_and_execute_parallel_pruning

from lib_phd_bo_puente.utility.fun_graphics import plot_summarize
import os


def evolution(folder_exec, control_parameters, folder_destino = ".", parallel = False, pruning = False):
    '''
    Este código evoluciona la burbuja de cavitación. Copia el código del repo Phd-BO-Puente, lo modifica con los parámetros dados y lo ejecuta.

    Inputs:
    
    '''

    #Cambio parametros
    # filename = folder_temp_sim + r"\\PSULSOAR.CPP"
    # values_json = folder_temp_sim + r"\\puente_control_parameters.json"
    # map_json = file_map
    # update_values_from_json(filename, values_json, map_json)

    #Compile and execute
    if parallel:
        if pruning:
            compile_and_execute_parallel_pruning(folder_exec, control_parameters, folder_destino, "")
        else:
            compile_and_execute_parallel(folder_exec, control_parameters, folder_destino, "")
    else:
        compile_and_execute(folder_exec, control_parameters, folder_destino, "")

    #Elimino thrash
    delete_trash_files(folder_destino)

    #Grafico
    file_data = os.path.join(folder_destino, "res6.dat")
    file_ps_data = os.path.join(folder_destino, "res9.dat")
    plot_summarize(file_data, file_ps_data, file_figure_name=os.path.join(folder_destino, "evolution_summarize.png"))


    return folder_destino
