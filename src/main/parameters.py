

'''
Constantes y Cond Iniciales
'''
factor_atm_to_pa = 101325
factor_s_to_mus = 1e6
PATM = 1*factor_atm_to_pa     # Pascals
T_AMB = 273.15 + 20.0              # Kelvin


NA = 6.022e23    # N Avogadro
KB = 1.380649e-23    # J/K


# Other physical constants
# https://www.omnicalculator.com/es/fisica/calculadora-de-la-viscosidad-del-agua
#http://hyperphysics.phy-astr.gsu.edu/hbasees/surten.html
#https://es.wikipedia.org/wiki/Velocidad_del_sonido
#http://hyperphysics.phy-astr.gsu.edu/hbasees/Sound/souspe2.html
RHO_AGUA = 998          # kg/m^3
VISCOSIDAD = 0.0010016       # Pa*s == kg/s.
VISCOSIDAD_K = 1.0034e-6  # m^2/s
S_SUP = 0.0728             # N/m
C_INF = 1482             # m/s

AMP_LIMITS = (1e-3, 1.4*PATM)  # Amplitudes limits. El limite inferior es para evitar problemas con escala log
FREQ_LIMITS = (30e3, 2e6)  # Frecuencias limits
SIGMA_DELTA = 1e-9 #[s]

TIME_LIMIT = 500e-6#3*80e-6#1e-2 # s, Tiempo máximo de simulación

#Nicolás:
# R_0 = 2.5e-6 # m, Radio inicial de la burbuja
R_DOT_0 = 0.0  # m/s, Velocidad inicial de la burbuja
TEMPERATURE_0 = T_AMB  # K, Temperatura inicial de la burbuja
# A_0 is now calculated as 1% of the initial radius in each simulation.
# A_0 = 5e-8#R_0/100  # m, Amplitud de inestabilidad inicial
A_DOT_0 = 0.0  # m/s, Velocidad de inestabilidad inicial

A_modes = [2, 3]
Q_modes = [2, 3]


#Variabilidad porcentual en las condiciones iniciales (1 = 100%). Initial conditions will be randomly generated in the range [value - value * sigma, value + value * sigma]
# sigma_R = 0.  # Variabilidad en el radio. A IMPLEMENTAR != 0
R_0_min = 0.5e-6
R_0_max = 5e-6


a_Ar = 0.137295
b_Ar =  3.201e-5
GAMMA = 5/3

from src.utility.math import Vol
# M_g is now calculated from the R_0 input in fun_differential_equations.py.
# M_g = 39.948*1.6605*10**(-27)*(PATM + 2*S_SUP/R_0)*Vol(R_0)/(KB*T_AMB) #Masaa de Ar
