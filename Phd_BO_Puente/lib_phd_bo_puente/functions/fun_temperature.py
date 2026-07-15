import numpy as np


def identify_T_max(folder):

    file = r"res6.dat"

    file_data = folder + file
    print("Identificando T_max en: ", file_data)

    #Intento cargar res6.dat. La primer fila hace referencia a los nombres de las variables
    try:
        data_raw = np.loadtxt(file_data, skiprows=1)
    except:
        print("No se pudo cargar el file res6.dat")
        return 0 #T_max = 0 si no se pudo cargar por algún motivo, es decir, no se ejecutó la evolución de Puente
    
    #Cargo el nombre de las variables
    with open(file_data) as f:
        variables = f.readline().split()

    #Creo un diccionario con los datos
    data = {}
    for i in range(len(variables)):
        data[variables[i]] = data_raw[:,i]

    #Identifico la máxima temperatura
    T_max = np.max(data['temperatura'])

    return T_max