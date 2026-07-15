
from src.main.parameters import T_AMB, GAMMA

def temperature(r, R_0 = None):
    if R_0 is None:
        from src.main.parameters import R_0
    
    return T_AMB*(r/R_0)**(3*(1-GAMMA))