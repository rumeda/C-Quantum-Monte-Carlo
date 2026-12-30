import numpy as np
import matplotlib.pyplot as plt


str='36x18Data.dat'
Jratio = np.loadtxt(str, usecols = {0})
OP = np.loadtxt(str, usecols = {1})
OPerror = np.loadtxt(str, usecols = {2})

str2='48x24Data.dat'
Jratio2 = np.loadtxt(str2, usecols = {0})
OP2 = np.loadtxt(str2, usecols = {1})
OPerror2 = np.loadtxt(str2, usecols = {2})

str3='24x12Data.dat'
Jratio3 = np.loadtxt(str3, usecols = {0})
OP3 = np.loadtxt(str3, usecols = {1})
OPerror3 = np.loadtxt(str3, usecols = {2})

str4='16x8Data.dat'
Jratio4 = np.loadtxt(str4, usecols = {0})
OP4 = np.loadtxt(str4, usecols = {1})
OPerror4 = np.loadtxt(str4, usecols = {2})

plt.figure(figsize = (8,6), dpi = 80)

plt.scatter(Jratio2,OP2,color ="blue", label="48x24")
plt.scatter(Jratio,OP, color ="red", label ="36x18")
plt.scatter(Jratio3,OP3, color ="green", label ="24x12")
plt.scatter(Jratio4,OP4, color ="cyan", label ="16x8")

plt.errorbar(Jratio2, OP2, yerr = OPerror2, fmt='.b')
plt.errorbar(Jratio, OP, yerr = OPerror, fmt='.r')
plt.errorbar(Jratio3, OP3, yerr = OPerror3, fmt='.g')
plt.errorbar(Jratio4, OP4, yerr = OPerror4, fmt='.c')

plt.xlabel('$J_{ratio}$', fontsize=18)
plt.ylabel('${OP}$', fontsize=18)
plt.title("OP vs J$_{ratio}$", fontsize=18)
plt.tick_params(labelsize=12)
plt.ylim(-0.001,1)
plt.legend()
#plt.show()
plt.savefig("OPvsJratio.pdf")



