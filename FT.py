#need to make infrastructure that adds up the stuff from the correlation function and takes an average
import numpy as np
import matplotlib.pyplot as plt
from itertools import product
import os
from mpl_toolkits.mplot3d import Axes3D
		
file1 = open("param.dat", "r")
s1 = file1.readline().strip()
s2 = file1.readline().strip()
s3 = file1.readline().strip()
s4 = file1.readline().strip()
s5 = file1.readline().strip()
s6 = file1.readline().strip()
s7 = file1.readline().strip()
s8 = file1.readline().strip()

size = s1.split()
J = s2.split()
beta = s3.split()
eql = s4.split()
bin = s5.split()
seed = s6.split()
model = s7.split()
N = s8.split()
	
x = int(size[0])
y = int(size[1])
z = int(size[2])
J1 = float(J[0])
J2 = float(J[1])
J3 = float(J[2])
b = float(beta[0])
EQ = int(eql[0])
binsize = int(bin[0])
binnum = int(bin[1])
S = int(seed[0])
#mod = string(model[0])
Ncolor = int(N[0])
print(x)
print(y)

print(binnum)

file1.close()

def fx(x):
	"A function that outputs the real space lattice point for x value"
	return x*3/2 
	
def fy(x,y):
	"A function that outputs the real space lattice point for y value"
	return (pow(3,1/2)+pow(3,1/2)/2)*y - (pow(3,1/2)/2)*((x+y)%2)
'''	
for y in range(0,y,1):
	for x in range(0,x,1):
		print(f'({x},{y}) -> ({fx(x)},{fy(x,y)})')
'''
b1x= 4*np.pi/(3*x)
b1y= -4*np.pi/(3*pow(3,1/2)*x)
b2= 4*np.pi/(3*pow(3,1/2)*y)

def kx(m1):
	"this is the kx wave vector where mx = m1"
	return m1*b1x

def ky(m1,m2):
	"this is the ky wave vector where mx=m1 and my=m2"
	return m1*b1y + m2*b2
	

def fit(x):
	return x/y * x 		

i=0
		
for m1 in range(int(-x/2), int(x/2), 1):
	if(kx(m1) >= -np.pi/pow(3,1/2) and kx(m1) <= np.pi/pow(3,1/2)):
		for m2 in range(int(-pow(x,2)/(2*y)), int(pow(x,2)/(2*y)), 1):
			if(ky(m1,m2) >= -np.pi/pow(3,1/2) and ky(m1,m2) <= np.pi/pow(3,1/2)):
				i=i+1
				#print(i)
				#print(f'{kx(m1):.5f} {ky(m1,m2):.5f}')
				
wavevectors = np.zeros([i,2])
fxarray = np.zeros(i)
fyarray = np.zeros(i)
Z = np.zeros([i,i])
l=len(fxarray)
j=0
for m1 in range(int(-x/2), int(x/2), 1):
	if(kx(m1) >= -np.pi/pow(3,1/2) and kx(m1) <= np.pi/pow(3,1/2)):
		for m2 in range(int(-pow(x,2)/(2*y)), int(pow(x,2)/(2*y)), 1):
			if(ky(m1,m2) >= -np.pi/pow(3,1/2) and ky(m1,m2) <= np.pi/pow(3,1/2)):
				wavevectors[j] = [kx(m1),ky(m1,m2)]
				fxarray[j] = kx(m1)
				fyarray[j] = ky(m1,m2)
				j=j+1
				
'''	
print(len(wavevectors))
for f in range(0,len(wavevectors),1):
		print(f'({wavevectors[f][0]} , {wavevectors[f][1]}')
'''	



file = open("Correlation.dat","r")
c1 = np.loadtxt("Correlation.dat", usecols={0})
c2 = np.loadtxt("Correlation.dat", usecols={1})
c3 = np.loadtxt("Correlation.dat", usecols={2}) - 1.0/Ncolor
file.close()

peak = [0., 0.]
nbr = [0,b2]


#make an array of length (x*y)-1
narr = np.zeros((x*y))
narrerror = np.zeros((x*y))
SCFT = np.zeros(len(wavevectors))

#this is going to read all the values of the bins and take their average and maybe standard deviation
# narr[(j*x)+i] is the average C(x,y) value
for c in range(0,binnum, 1):
	for i in range(0,(x*y), 1): 
		narr[(((c*(x*y))+i)%(x*y))] += c3[((c*(x*y))+i)]/binnum

#this is going to use the averages to do the FT
# wavevectors[c][0] & wavevectors[c][1] are the x and y wave vectors respectively
# fx(i) & fy(i,j) are the real space values where fx(i) + fy(i,j) = r(x,y)
# SCFT holds the values equal to C(k)
for c in range(0,len(wavevectors),1):
	for j in range(0,y,1):
		for i in range(0,x,1):
			SCFT[c] += narr[(j*x)+i]*np.cos(wavevectors[c][0]*fx(i)+wavevectors[c][1]*fy(i,j))


		
#SCFT = SCFT/(x*y) #(I need this b/c it is part of the equation but it makes the numbers small so I won't use it unless making comparisons 
#of graphs with different lattice sizes

#do a loop over number of bins and do above calculation
SCFTmax = np.zeros(binnum)
SCFTnear = np.zeros(binnum)
OP = np.zeros(binnum)

'''
#This method finds the maximum of SCFT instead of knowing the maximum occurs at (0,0)
result1=np.where(SCFT==max(SCFT))
max = int(result1[0])
near = max + 1

for c in range(0,binnum, 1):
	for j in range(0,y,1):
			for i in range(0,x,1):
				SCFTmax[c] += c3[((j*x)+i)+c*x*y]*np.cos(wavevectors[max][0]*fx(i)+wavevectors[max][1]*fy(i,j))
				SCFTnear[c] += c3[((j*x)+i)+c*x*y]*np.cos(wavevectors[near][0]*fx(i)+wavevectors[near][1]*fy(i,j))
print(SCFTmax)
print(SCFTnear)				
'''

#this method is used instead of the one above because we know the peak will be at (0,0)
for c in range(0,binnum, 1):
	for j in range(0,y,1):
			for i in range(0,x,1):
				SCFTmax[c] += c3[((j*x)+i)+c*x*y]*np.cos(peak[0]*fx(i)+peak[1]*fy(i,j))
				SCFTnear[c] += c3[((j*x)+i)+c*x*y]*np.cos(nbr[0]*fx(i)+nbr[1]*fy(i,j))

				
for n in range(0,binnum,1):
	OP[n] = 1-(SCFTnear[n]/SCFTmax[n])


OPmean = np.average(OP)
OPstd = np.std(OP)


file2=open("CorrelationCompiled.dat", "w")
for c in range(0,len(wavevectors),1):
		file2.write(f'{wavevectors[c][0]:.5f} {wavevectors[c][1]:.5f} {SCFT[c]:.5f} \n')
file2.close()


file3=open("OP.dat","w")
for c in range(0,len(OP),1):
	file3.write(f'{OP[c]:.5f} \n')
file3.close()

Jratio = J2/J1
latticestiffnessx = np.loadtxt('DataFile.dat',usecols={4})
latticestiffnessy = np.loadtxt('DataFile.dat',usecols={5})
avglattxstiff = np.average(latticestiffnessx)
avglattystiff = np.average(latticestiffnessy)
lattxstiffstd = np.std(latticestiffnessx)
lattystiffstd = np.std(latticestiffnessy)

#JratiovsOP.py and JratiovsLstiff.py pull from these values 
file4 = open("OPmean.dat","w")
file4.write(f'{Jratio:.4f} {OPmean:.5f} {OPstd:.5f} {avglattxstiff:.5f} {lattxstiffstd:.5f} {avglattystiff:.5f} {lattystiffstd:.5f}\n')
file4.close()

fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('SCFT')
#if you want to normalize the peaks
#SCFT = SCFT/max(SCFT) 
#ax.set_zlim(0,1)
#print(max(SCFT))
ax.set_zlim(0,51.881)
#F can be used instead of SCFT if you want to save on computation time for extremely large lattices
#F=np.loadtxt('CorrelationCompiled.dat', usecols={2}) 
ax.plot_trisurf(fxarray, fyarray, SCFT,cmap='viridis', edgecolor='none')
ax.set_title("{}x{} with Jratio={:.3f}".format(x,y,Jratio))
plt.show()
#plt.savefig("{}x{}withJratio={:.3f}.pdf".format(x,y,Jratio))

















