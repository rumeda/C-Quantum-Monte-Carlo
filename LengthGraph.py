import numpy as np
import matplotlib.pyplot as plt

str='Stiffness.data'

Xstiff = np.loadtxt(str, usecols = {0})
XstiffError = np.loadtxt(str, usecols = {1})
Ystiff = np.loadtxt(str, usecols = {2})
YstiffError = np.loadtxt(str, usecols = {3})
InvL=np.loadtxt(str, usecols = {4})
Ncolors = np.loadtxt(str, usecols = {5})
cdict = {2: 'blue', 3: 'green', 4: 'yellow', 5:'purple'}


fig, ax = plt.subplots()
ax.set_xlabel(r'$\frac{1}{L}$', fontsize=14)
ax.set_ylabel(r'$\mathit{Stiffness}$', fontsize=10)
ax.set_title(r'$\mathit{Stiffness}$ vs $\frac{1}{L}$ with $\beta$ = 22')

#plt.errorbar(Ncolors, Xstiff, xerr=0, yerr = XstiffError, fmt='.r')
#plt.errorbar(Ncolors, Ystiff, xerr=0, yerr = YstiffError, fmt='.b')
for g in np.unique(Ncolors):
    ix = np.where(Ncolors == g)
    scatter = ax.scatter(InvL[ix], Xstiff[ix], c = cdict[g], label = int(g), s = 20)
ax.legend(loc="upper left", title = "$N_{color}$")

plt.xlim(0.04,0.26)
plt.ylim(0,0.55)
plt.xticks(InvL,[r'$\frac{1}{4}$',r'$\frac{1}{6}$',r'$\frac{1}{8}$',r'$\frac{1}{10}$',r'$\frac{1}{12}$',r'$\frac{1}{14}$',r'$\frac{1}{16}$'])
fig.tight_layout()

plt.savefig('InvLenGraph.pdf')
plt.show()


