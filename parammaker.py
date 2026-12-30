import numpy as np
import os
from itertools import product
'''
plan: to use parammaker 2 to make the min, max, and step for this
'''

file1 = open("list.dat", "r")
#do I need to close this somewhere? It isn't effecting the code negatively...
s1 = file1.readline().strip()
s2 = file1.readline().strip()
s3 = file1.readline().strip()
s4 = file1.readline().strip()
s5 = file1.readline().strip()
s6 = file1.readline().strip()
s7 = file1.readline().strip()
s8 = file1.readline().strip()
s9 = file1.readline().strip()
s10 = file1.readline().strip()
s11 = file1.readline().strip()
s12 = file1.readline().strip()

x = s1.split()
y = s2.split()
z = s3.split()
Jratio = s4.split()
J3 = s5.split()
beta = s6.split() #can get rid of this and make Bmin = 2*float(y[0]) and Bmax = 2*float(y[1]) and Bstep = 2*float(y[2])
EQL = s7.split() #can get rid of this and have EQmin = 6250*float(y[0]) and so on
binsize = s8.split() # can do binsizemin = 10*EQmin/20
nbin = s9.split() #can just make this 20
SEED = s10.split() 
model = s11.split()
N = s12.split()

tol = 0.001
xrange=np.arange(float(x[0]),float(x[1])+tol,float(x[2]))
yrange=np.arange(float(y[0]),float(y[1])+tol,float(y[2]))
zrange=np.arange(float(z[0]),float(z[1])+tol,float(z[2]))
Jrange=np.arange(float(Jratio[0]),float(Jratio[1])+tol,float(Jratio[2]))
J3range=np.arange(float(J3[0]),float(J3[1])+tol,float(J3[2]))
Betarange=np.arange(float(beta[0]),float(beta[1])+tol,float(beta[2]))
EQLrange=np.arange(float(EQL[0]),float(EQL[1])+tol,float(EQL[2]))
BinSizerange=np.arange(float(binsize[0]),float(binsize[1])+tol,float(binsize[2]))
Nbinrange=np.arange(float(nbin[0]),float(nbin[1])+tol,float(nbin[2]))
SEEDrange=np.arange(float(SEED[0]),float(SEED[1])+tol,float(SEED[2]))
Nrange=np.arange(float(N[0]),float(N[1])+tol,float(N[2]))

Bmin = 2*float(y[0])
Bmax = 2*float(y[1])
Bstep = 2*float(y[2])
EQmin = 6250*float(y[0])
EQmax = 6250*float(y[1])
EQstep = 6250*float(y[2])
binsizemin = 10*EQmin/20
binsizemax = 10*EQmax/20
binsizestep = 10*EQstep/20

Brange = np.arange(Bmin, Bmax+tol, Bstep)
Erange = np.arange(EQmin, EQmax+tol, EQstep)
BinSZrange = np.arange(binsizemin, binsizemax+tol, binsizestep)
NBNrange = [20]


print(xrange)
print(yrange)
print(zrange)
print(Jrange)
print(J3range)
print(Betarange)
print(EQLrange)
print(BinSizerange)
print(Nbinrange)
print(SEEDrange)
print(Nrange)
print(model)

file1.close()
dir1='data'
os.system("mkdir {:s}".format(dir1))
for dir2 in product(xrange,yrange,zrange,Jrange,J3range,Betarange,EQLrange,BinSizerange,Nbinrange,SEEDrange,model,Nrange):
	os.system(f'mkdir data{os.sep:s}x_{dir2[0]:.0f}_y_{dir2[1]:.0f}_z_{dir2[2]:.0f}_Jratio_{dir2[3]:.4f}_J3_{dir2[4]:.0f}_Beta_{dir2[5]:.2f}_EQL_{dir2[6]:.0f}_BinSize_{dir2[7]:.0f}_Nbin_{dir2[8]:.0f}_SEED_{dir2[9]:.0f}_{dir2[10]:s}_Ncolor_{dir2[11]:.0f}')
	file=open(f'data{os.sep:s}x_{dir2[0]:.0f}_y_{dir2[1]:.0f}_z_{dir2[2]:.0f}_Jratio_{dir2[3]:.4f}_J3_{dir2[4]:.0f}_Beta_{dir2[5]:.2f}_EQL_{dir2[6]:.0f}_BinSize_{dir2[7]:.0f}_Nbin_{dir2[8]:.0f}_SEED_{dir2[9]:.0f}_{dir2[10]:s}_Ncolor_{dir2[11]:.0f}{os.sep:s}param.dat','w')
	file.write(f'{dir2[0]:.0f} {dir2[1]:.0f} {dir2[2]:.0f} \n')
	#solve J1 and J2 here 
	J1 = 1/(1+dir2[3])
	J2 = 1 - J1
	file.write(f'{J1} {J2} {dir2[4]:.0f} \n')
	file.write(f'{dir2[5]:.2f} \n')
	file.write(f'{dir2[6]:.0f} \n')
	file.write(f'{dir2[7]:.0f} {dir2[8]:.0f} \n')
	file.write(f'{dir2[9]:.0f} \n')
	file.write(f'{dir2[10]:s} \n')
	file.write(f'{dir2[11]:.0f} \n')
	file.close()

	
	
	
file1=open('jobsfile.bat','w')
file1.close()
i=0
for dir2 in product(xrange,yrange,zrange,Jrange,J3range,Betarange,EQLrange,BinSizerange,Nbinrange,SEEDrange,model,Nrange):
	#i=i+1
	#if(i%3 == 0):
	#	file2=open('jobsfile.bat','a')
	#	file2.write(f'cd data{os.sep:s}x_{dir2[0]:.0f}_y_{dir2[1]:.0f}_z_{dir2[2]:.0f}_Jratio_{dir2[3]:.4f}_J3_{dir2[4]:.0f}_Beta_{dir2[5]:.2f}_EQL_{dir2[6]:.0f}_BinSize_{dir2[7]:.0f}_Nbin_{dir2[8]:.0f}_SEED_{dir2[9]:.0f}_{dir2[10]:s}_Ncolor_{dir2[11]:.0f}\n..{os.sep:s}..{os.sep:s}Final.exe\ncd ..{os.sep:s}..\n')
	#else:
	#	file2=open('jobsfile.bat','a')
	#	file2.write(f'cd data{os.sep:s}x_{dir2[0]:.0f}_y_{dir2[1]:.0f}_z_{dir2[2]:.0f}_Jratio_{dir2[3]:.4f}_J3_{dir2[4]:.0f}_Beta_{dir2[5]:.2f}_EQL_{dir2[6]:.0f}_BinSize_{dir2[7]:.0f}_Nbin_{dir2[8]:.0f}_SEED_{dir2[9]:.0f}_{dir2[10]:s}_Ncolor_{dir2[11]:.0f}\n..{os.sep:s}..{os.sep:s}Final.exe &\ncd ..{os.sep:s}..\n')
	file2=open('jobsfile.bat','a')
	file2.write(f'cd data{os.sep:s}x_{dir2[0]:.0f}_y_{dir2[1]:.0f}_z_{dir2[2]:.0f}_Jratio_{dir2[3]:.4f}_J3_{dir2[4]:.0f}_Beta_{dir2[5]:.2f}_EQL_{dir2[6]:.0f}_BinSize_{dir2[7]:.0f}_Nbin_{dir2[8]:.0f}_SEED_{dir2[9]:.0f}_{dir2[10]:s}_Ncolor_{dir2[11]:.0f}\n..{os.sep:s}..{os.sep:s}Final.exe\ncd ..{os.sep:s}..\n')

#file2.close()	







