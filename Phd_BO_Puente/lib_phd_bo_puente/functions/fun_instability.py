import numpy as np


def puente_instabilities(folder_sim, VISCOSIDAD_K, S_SUP, RHO_AGUA):
    #Dada la evolución de puente, computo las inestabilidades


    #Cargo la solución de puente    
    file_data = f"{folder_sim}/res6.dat"
    
    #Cargo file res6.dat. La primer fila hace referencia a los nombres de las variables
    data_raw = np.loadtxt(file_data, skiprows=1)

    #Cargo el nombre de las variables
    with open(file_data) as f:
        variables = f.readline().split()

    #Creo un diccionario con los datos
    data = {}
    for i in range(len(variables)):
        data[variables[i]] = data_raw[:,i]

    #Separo las variables "radio" y "velocidad"
    t_array = data["tiempo"]
    r_array = data["radio"]
    r_dot_array = data["velocidad"]
    r_dot_dot_array = data["aceleracion"]

    #Cargo la presión acústica aplicada
    file_data_pressure = f"{folder_sim}/res9.dat"
    #Cargo file res6.dat. La primer fila hace referencia a los nombres de las variables
    data_pressure_raw = np.loadtxt(file_data_pressure, skiprows=1)

    #Cargo el nombre de las variables
    with open(file_data_pressure) as f:
        variables_pressure = f.readline().split()

    #Creo un diccionario con los datos
    data_pressure = {}
    for i in range(len(variables_pressure)):
        data_pressure[variables_pressure[i]] = data_pressure_raw[:,i]

    #Separo la variable "f"
    f_array = data_pressure["f"]

    #Creo una función que, dada t, devuelva la interpolación de r, r_dot, r_dot_dot y f
    r_interp = lambda t: np.interp(t, t_array, r_array)
    r_dot_interp = lambda t: np.interp(t, t_array, r_dot_array)
    r_dot_dot_interp = lambda t: np.interp(t, t_array, r_dot_dot_array)
    f_interp = lambda t: np.interp(t, t_array, f_array)
    


    def instability_derivative(t, y):

        a, a_dot = y[0], y[1]

        #Hago la interpolación
        f_acustic_pressure = f_interp(t)
        r = r_interp(t)
        r_dot = r_dot_interp(t)
        r_dot_dot = r_dot_dot_interp(t)

        n = 2

        delta = min(np.sqrt(VISCOSIDAD_K / (2*np.pi*f_acustic_pressure)), r / 2/n)
        beta_n = (n-1)*(n+1)*(n+2)

        A_n = (n-1)*r_dot_dot/r - beta_n*S_SUP/RHO_AGUA/r**3 - 2*VISCOSIDAD_K*r_dot/r**3*( (n-1)*(n+2) + 2*n*(n+2)*(n-1)*delta/r  )
        B_n = 3*r_dot/r + 2*VISCOSIDAD_K/r**2*( (n+2)*(2*n+1) - 2*n*(n+2)**2*delta/r )
        # Second order homogeneous ODE
        a_dot_dot = A_n*a - B_n*a_dot  

        dydt = np.array([a_dot, a_dot_dot])

        return dydt

    #Resuelvo con solve_ivp
    from scipy.integrate import solve_ivp

    A_0 = r_array[0]/10
    A_DOT_0 = 0
    y0 = np.array([A_0, A_DOT_0])  # Initial conditions: a(0) = 5e-8 m, a_dot(0) = 0 m/s
    t_span = (t_array[0], t_array[-1])

    sol = solve_ivp(instability_derivative, t_span, y0, t_eval=t_array, method='RK45', rtol=1e-6, atol=1e-9)



    #Guardo resultados en res10.dat. El formato debe ser tiempo, a, a_dot
    file_instability_data = f"{folder_sim}/res10.dat"
    with open(file_instability_data, 'w') as f:
        f.write('tiempo a a_dot I\n')
        for i in range(len(sol.t)):
            f.write(f'{sol.t[i]} {sol.y[0][i]} {sol.y[1][i]} {sol.y[0][i]/r_interp(sol.t[i])}\n')

    return 


def puente_analysis(file_data, file_ps_data, file_instability_data, tau_ignore = 0):
    """
    Ignorando el primer ciclo de la onda acústica, calculo:
    - T_max: temperatura máxima alcanzada durante la simulación
    - stable: si la burbuja se volvió inestable o no
    - T_max_before_instability: temperatura máxima alcanzada antes de que la burbuja se vuelva inestable

    """
    #Cargo files

    def cargo_file(file_data):
        data_raw = np.loadtxt(file_data, skiprows=1)
        #Cargo el nombre de las variables
        with open(file_data) as f:
            variables = f.readline().split()
        #Creo un diccionario con los datos
        data = {}
        for i in range(len(variables)):
            data[variables[i]] = data_raw[:,i]

        return data
    
    data = cargo_file(file_data)
    data_ps = cargo_file(file_ps_data)
    data_instability = cargo_file(file_instability_data)

    #Ignoro el primer ciclo de la onda acústica. Cada archivo tiene su propio tiempo
    if tau_ignore > 0:
        t_ignore_data = tau_ignore
        t_ignore_ps = tau_ignore
        t_ignore_instability = tau_ignore

        data_indices = np.where(data["tiempo"] >= t_ignore_data)[0]
        data_ps_indices = np.where(data_ps["tiempo"] >= t_ignore_ps)[0]
        data_instability_indices = np.where(data_instability["tiempo"] >= t_ignore_instability)[0]

        for key in data.keys():
            data[key] = data[key][data_indices]
        for key in data_ps.keys():
            data_ps[key] = data_ps[key][data_ps_indices]
        for key in data_instability.keys():
            data_instability[key] = data_instability[key][data_instability_indices]

    #Determino la máxima temperatura alcanzada
    T_max = np.max(data["temperatura"])


    #Determino si se volvió inestable. Luego, calculo la temperatura máxima previa a la inestabilidad
    r_interp = lambda t: np.interp(t, data["tiempo"], data["radio"])
    stable = True
    I_array =np.abs(data_instability["a"] / r_interp(data_instability["tiempo"]))
    if np.any(I_array >= 1):
        stable = False
        # print("La burbuja se volvió inestable")

    #Determino el tiempo en el que se volvió inestable
    t_instability_index = np.where(I_array >= 1)[0]
    if len(t_instability_index) > 0:
        t_instability = data_instability["tiempo"][t_instability_index[0]]
        #Calculo la temperatura máxima previa a la inestabilidad
        T_before_instability = data["temperatura"][np.where(data["tiempo"] <= t_instability)[0]]
        T_max_before_instability = np.max(T_before_instability)
    else:
        T_max_before_instability = np.max(data["temperatura"])

    return T_max, stable, T_max_before_instability

