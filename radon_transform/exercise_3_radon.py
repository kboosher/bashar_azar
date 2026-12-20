import numpy as np
import scipy as sp
from matplotlib import pyplot as plt

M = 100
N = 3*M

K = 25
L = 2*np.pi*K

d = np.pi/L



def radon(func):
    rad_data = np.zeros((2*M+1,N))
    s = np.linspace(-1,1)
    for j in range(-M,M+1):
        for k in range(N):
            #Discretization
            t = j*d
            thetha = k * np.pi/N
            #Transformation
            x = t*np.cos(thetha)-s*np.sin(thetha)
            y = t*np.sin(thetha) + s*np.cos(thetha)
            #DRT
            rad_data[j+M,k] = np.trapezoid(func(x,y),s)
    return rad_data


def window(s,a):
    return (np.abs(s) <= a).astype(float)

def rect(x,y,a,b):
    return window(x,a)*window(y,b)



x = np.linspace(-10,10)
y = np.linspace(-10,10)

X,Y = np.meshgrid(x,y)
Z1 = rect(X,Y, a = 1, b = 3)
Z2 = rect(X,Y, a = 10, b = 5)
Z3 = rect(X,Y, a = 4, b = 9)


rad1 = radon(lambda x,y: rect(x,y, a = 1, b = 3))
rad2 = radon(lambda x,y: rect(x,y, a = 2, b = 1))
rad3 = radon(lambda x,y: rect(x,y, a = 1, b = 1))



fig, ax = plt.subplots(3, 2, figsize=(10, 4))
im1 = ax[0,0].imshow(Z1, origin="lower")
im2 = ax[0,1].imshow(rad1, origin="lower")
im3 = ax[1,0].imshow(Z2, origin="lower")
im4 = ax[1,1].imshow(rad2, origin="lower")
im5 = ax[2,0].imshow(Z3, origin="lower")
im6 = ax[2,1].imshow(rad3, origin="lower")

plt.tight_layout()
plt.show()
