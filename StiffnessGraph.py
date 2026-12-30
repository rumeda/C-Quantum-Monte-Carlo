import numpy as np
import matplotlib.pyplot as plt

str='Stiffness.data'


Xstiff = np.loadtxt(str, usecols = {0})
XstiffError = np.loadtxt(str, usecols = {1})
Ystiff = np.loadtxt(str, usecols = {2})
YstiffError = np.loadtxt(str, usecols = {3})

Ncolors = np.loadtxt(str, usecols = {5})

plt.figure(figsize = (8,6), dpi = 80)
plt.title(r'$N_{sites}$=36x18 with $\beta$=36')
plt.scatter(Ncolors, Xstiff, 50, color="red" , label='average Xstiffness')
plt.scatter(Ncolors, Ystiff, 10, color="blue" , label='average Ystiffness')
#plt.errorbar(Ncolors, Xstiff, xerr=0, yerr = XstiffError, fmt='.r')
#plt.errorbar(Ncolors, Ystiff, xerr=0, yerr = YstiffError, fmt='.b')
#error bars are really small, I don't know what to do

#plt.scatter(Ncolors, Zstiff, 50, color="green" , label='average Zstiffness')
plt.xlabel('$N_{colors}$')
plt.ylabel(r'$\mathit{Stiffness}$')

plt.legend(loc='upper right')
'''
plt.savefig('StiffnessGraph.pdf')
'''
plt.show()

#make a stiffness vs 1/L and have different values of N (up to 5) 
