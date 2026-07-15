#En este .py estudio los casos en los que Borland da error


import access_path

from lib_phd_bo_puente.utility.fun_process import compile_and_execute


#Compile and execute
folder_destino = r"..\\data\\outputs\\temp\\puente_1"

try:
    compile_and_execute(folder_destino)
except Exception as e:
    print(e)

print("Continuo ejecucion")