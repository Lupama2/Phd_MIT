import numpy as np
import json

def delta_pressure_wave(t, Amp, fi, sigma_delta):
    '''
    Onda de presión acústica deltiforme. Debería ser copia exacta del código delta_pressure_wave del código de puente en FUNCTIONS.CPP
    
    '''
    delta = Amp*1/(sigma_delta*np.sqrt(2*np.pi))*np.exp(-((t-fi)/sigma_delta)**2/2)

    return delta


def pressure_waves(t, R, control_parameters_file):
    '''
    Calcula las distintas componentes de las ondas de presión acústica en función del tiempo
    

    '''

    #Cargo el archivo control_parameters_file del tipo json
    with open(control_parameters_file) as f:
        control_parameters = json.load(f)

    #Busco los parámetros. Si no están, los defino en 0
    Amp_1 = control_parameters.get("Amp_1", 0)
    f_1 = control_parameters.get("f_1", 0)
    w_1 = 2 * np.pi * f_1  # Frecuencia angular
    fi_1 = control_parameters.get("fi_1", 0)

    Amp_2 = control_parameters.get("Amp_2", 0)
    f_2 = control_parameters.get("f_2", 0)
    w_2 = 2 * np.pi * f_1  # Frecuencia angular
    fi_2 = control_parameters.get("fi_2", 0)

    Amp_3 = control_parameters.get("Amp_3", 0)
    f_3 = control_parameters.get("f_3", 0)
    w_3 = 2 * np.pi * f_1  # Frecuencia angular
    fi_3 = control_parameters.get("fi_3", 0)

    sigma_delta = control_parameters.get("sigma_delta", 1e-3) #valor por defecto en PSULSO.CPP
    
    Amp_delta_1 = control_parameters.get("Amp_delta_1", 0)
    fi_delta_1 = control_parameters.get("fi_delta_1", 0)

    Amp_delta_2 = control_parameters.get("Amp_delta_2", 0)
    fi_delta_2 = control_parameters.get("fi_delta_2", 0)

    Amp_delta_3 = control_parameters.get("Amp_delta_3", 0)
    fi_delta_3 = control_parameters.get("fi_delta_3", 0)

    Amp_delta_4 = control_parameters.get("Amp_delta_4", 0)
    fi_delta_4 = control_parameters.get("fi_delta_4", 0)

    Amp_delta_5 = control_parameters.get("Amp_delta_5", 0)
    fi_delta_5 = control_parameters.get("fi_delta_5", 0)

    c_L = control_parameters.get("c_L", 1480.0) #valor por defecto en PSULSO.CPP   

    #Imprimo todos los valores
    print(f"Amp_1: {Amp_1}, f_1: {f_1}, fi_1: {fi_1}")
    print(f"Amp_2: {Amp_2}, f_2: {f_2}, fi_2: {fi_2}")
    print(f"Amp_3: {Amp_3}, f_3: {f_3}, fi_3: {fi_3}")

    #presiones acústicas sinusoidales
    
    ps_sin_1 = Amp_1*np.sin(w_1*(t+R/c_L)-fi_1)
    ps_sin_2 = Amp_2*np.sin(w_2*(t+R/c_L)-fi_2)
    ps_sin_3 = Amp_3*np.sin(w_3*(t+R/c_L)-fi_3) 
    ps_delta_1 = delta_pressure_wave(t, Amp_delta_1, fi_delta_1, sigma_delta)
    ps_delta_2 = delta_pressure_wave(t, Amp_delta_2, fi_delta_2, sigma_delta)
    ps_delta_3 = delta_pressure_wave(t, Amp_delta_3, fi_delta_3, sigma_delta)
    ps_delta_4 = delta_pressure_wave(t, Amp_delta_4, fi_delta_4, sigma_delta)
    ps_delta_5 = delta_pressure_wave(t, Amp_delta_5, fi_delta_5, sigma_delta)

    ps = ps_sin_1 + ps_sin_2 + ps_sin_3 + ps_delta_1 + ps_delta_2 + ps_delta_3 + ps_delta_4 + ps_delta_5

    return ps, ps_sin_1, ps_sin_2, ps_sin_3, ps_delta_1, ps_delta_2, ps_delta_3, ps_delta_4, ps_delta_5