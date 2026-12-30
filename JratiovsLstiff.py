import numpy as np
import matplotlib.pyplot as plt


str='36x18Data.dat'
Jratio = np.loadtxt(str, usecols = {0})
Xstiff = np.loadtxt(str, usecols = {3})
Xstifferror = np.loadtxt(str, usecols = {4})

str2='48x24Data.dat'
Jratio2 = np.loadtxt(str2, usecols = {0})
Xstiff2 = np.loadtxt(str2, usecols = {3})
Xstifferror2 = np.loadtxt(str2, usecols = {4})

str3='24x12Data.dat'
Jratio3 = np.loadtxt(str3, usecols = {0})
Xstiff3 = np.loadtxt(str3, usecols = {3})
Xstifferror3 = np.loadtxt(str3, usecols = {4})

str4='16x8Data.dat'
Jratio4 = np.loadtxt(str4, usecols = {0})
Xstiff4 = np.loadtxt(str4, usecols = {3})
Xstifferror4 = np.loadtxt(str4, usecols = {4})

plt.figure(figsize = (8,6), dpi = 80)

plt.scatter(Jratio2,Xstiff2,color ="blue", label="48x24")
plt.scatter(Jratio,Xstiff, color ="red", label ="36x18")
plt.scatter(Jratio3,Xstiff3, color ="green", label ="24x12")
plt.scatter(Jratio4,Xstiff4, color ="cyan", label ="16x8")

plt.errorbar(Jratio2, Xstiff2, yerr = Xstifferror2, fmt='.b')
plt.errorbar(Jratio, Xstiff, yerr = Xstifferror, fmt='.r')
plt.errorbar(Jratio3, Xstiff3, yerr = Xstifferror3, fmt='.g')
plt.errorbar(Jratio4, Xstiff4, yerr = Xstifferror4, fmt='.c')

plt.xlabel('$J_{ratio}$', fontsize=18)
plt.ylabel('${Stiffness}$', fontsize=18)
plt.title("Stiffness vs J$_{ratio}$", fontsize=18)
plt.xlim(-0.001,1.1)
plt.ylim(-0.001,18)
plt.tick_params(labelsize=12)
plt.legend()
#plt.show()
plt.savefig("StiffnessvsJratio.pdf")
