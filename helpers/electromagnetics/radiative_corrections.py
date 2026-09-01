import numpy as np
from scipy.special import spence

from helpers.constants import me


def Li2(z: np.ndarray)->np.ndarray:
    """
    Goal:
        Compute the dilogarithm function Li2(z) for a given complex argument z, sum_{n=1}^{infinity} z^n/n^2 conventions.
    Input:
        z (NDArray) -> complex argument
    Output:
        Li2 (NDArray) -> dilogarithm function value
    """
    return spence(1-z)



def K(z: np.ndarray, zp: np.ndarray, zm: np.ndarray) -> np.ndarray:
    """
    Goal:
        Helper function for Ieps
    Input:
        z (NDArray)  -> complex argument
        zp (NDArray) -> complex argument
        zm (NDArray) -> complex argument
    Output:
        K (NDArray) -> function value
    """
    term1   = .5 * np.log(((z-zm)*(zp-z))/((zp+z)*(zm+z)))**2
    term2   = 2. * Li2(2*zm*(zp-z)/((zp-zm)*(zm+z)))
    term3   = 2. * Li2(-2*zp*(zm+z)/((zp-zm)*(zp-z)))

    return -term1-term2-term3
def Ieps(b1: np.ndarray, b2: np.ndarray, y12: np.ndarray) -> np.ndarray:
    """
    Goal:
        Function arising from the dim-reg treatement of (p_{e_1}.p_{gamma})^{-1}(p_{e_2}.p_{gamma})^{-1}
    Input:
        b1 (NDArray) -> velocity of electron 1
        b2 (NDArray) -> velocity of electron 2
        y12 (NDArray)   -> cosine of angle between electron 1 and electron 2
    Output:
        Ieps (NDArray) -> function value
    """

    a   = b1**2 + b2**2 - 2*b1*b2*y12
    b   = 1/a*(b1**2*b2**2 - (b1*b2*y12)**2)
    c   = np.sqrt(b/4/a)
    zp  = 1/np.sqrt(b)*(1+np.sqrt(1-b))
    zm  = 1/np.sqrt(b)*(1-np.sqrt(1-b))
    x1  = 1/a*(b1**2 - b1*b2*y12)
    x2  = 1/a*(b2**2 - b1*b2*y12)
    z1  = 1/(2*c)*(np.sqrt(x1**2 + 4*c**2) - x1)
    z2  = 1/(2*c)*(np.sqrt(x2**2 + 4*c**2) + x2)

    return (K(z=z2,zp=zp,zm=zm) - K(z=z1,zp=zp,zm=zm))*(1-b1*b2*y12)/np.sqrt(a*(1-b))

def gSirlin(Ee1: np.ndarray, Ee2: np.ndarray, y12: np.ndarray, Q: float, mu: float) -> np.ndarray:
    """
    Goal:
        Compute the Sirlin function gSirlin(eps, y12, Delta) for radiative corrections in double beta decay.
    Input:  
        Ee1    (NDArray) -> energy of electron 1 [MeV]
        Ee2    (NDArray) -> energy of electron 2 [MeV]  
        y12    (NDArray) -> cosine of angle between electron 1 and electron 2
        Q      (float)   -> Q-value of the decay [MeV]
        mu     (float)   -> 't Hooft parameter [MeV]
    Output:
        gSirlin (NDArray) -> function value
    """

    b1   = np.sqrt(1-(me/Ee1)**2)
    b2   = np.sqrt(1-(me/Ee2)**2)
    w1   = np.arctanh(b1)
    w2   = np.arctanh(b2)
    A0   = 1-b1*b2*y12
    s    = 2*me**2+2*Ee1*Ee2*(1-b1*b2*y12)
    b12  = np.sqrt(1-4*me**2/s)
    w12  = np.arctanh(b12)
    Lmu  = np.log(mu**2/me**2)
    Qmeps= Q+2*me-Ee1-Ee2

    term1   = 6*w1/b1+6*w2/b2-8*w1**2/b1-8*w2**2/b2-8/b1*Li2(2*b1/(1+b1)) \
            -8/b2*Li2(2*b2/(1+b2))+2*(1+b12**2)/b12*(w12**2+Li2(2*b12/(1+b12))-np.pi**2/2)\
            +3*Lmu +Ieps(b1, b2, y12)
    term2   = 2*(np.log(me**2/(4*(Qmeps)**2)) + 137/30)*(3-2*(w1/b1+w2/b2)+(1+b12**2)/b12*w12)  \
            -4*me**2/(A0*Ee1*Ee2)*(b12*w12+w1*Ee2/(b1*Ee1)+w2*Ee1/(b2*Ee2))
    term3   = -Qmeps/A0*((1-b2/b1*y12)/Ee1+(1-b1/b2*y12)/Ee2\
            +Qmeps/(21*Ee1*Ee2)*(2-Ee1*Ee2/me**2*(b1/b2+b2/b1-2*b1*b2)*y12)\
            -w1/(3*b1*Ee1)*(2+me**2/(Ee1*Ee2)-(3-b1**2)*b2/b1*y12+Qmeps/(7*Ee1)*(1-y12*b2/b1))\
            -w2/(3*b2*Ee2)*(2+me**2/(Ee1*Ee2)-(3-b2**2)*b1/b2*y12+Qmeps/(7*Ee2)*(1-y12*b1/b2)))

    return np.real(term1+term2+term3)