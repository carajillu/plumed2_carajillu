def m_v(v, v0, delta):
    m=(v-v0)/delta
    return m

def Son_m(m, k):
    S_on=0
    if (m<=0):
       S_on=0
    elif ((m>0) and (m<1)):
       S_on=k*(3*pow(m,4)-2*pow(m,6))
    else:
       S_on=k
    return S_on

def Soff_m( m,  k):
    S_off=0
    if (m<=0):
        S_off=k
    elif ((m>0) and (m<1)):
        S_off=k*(3*pow((m-1),4)-2*pow((m-1),6))
    else:
        S_off=0
    return S_off

import numpy as np



def calculate_mind(min_r: float, r: np.ndarray,
                   theta: float, 
                   Rmax: float, deltaRmax: float):
   
    n_atoms = len(r)

    # overlap safeguard
    if min_r < 0.01:
        mind = 0.0
        d_mind_dx = np.zeros(n_atoms)
        d_mind_dy = np.zeros(n_atoms)
        d_mind_dz = np.zeros(n_atoms)
        exp_rj = np.zeros(n_atoms)

        return mind

    # math trick to avoid overflow
    max_val = theta / min_r

    exp_rj = np.zeros(n_atoms)

    valid = r <= (Rmax + deltaRmax)

    exp_rj[valid] = np.exp(theta / r[valid] - max_val)
    sum_exp = np.sum(exp_rj)

    denom = max_val + np.log(sum_exp)
    mind = theta / denom

    return mind
