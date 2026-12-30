import numpy as np
import matplotlib.pyplot as plt

plt.figure(figsize = (8,6), dpi = 80)
plt.title("The Reciprocal Lattice of the Honeycomb Lattice")
#plt.title(r'$m_{2}$ vs $m_{1}$')
#plt.title(r'$k_{y}$ vs $k_{x}$')

Lx= 24
Ly= 12

b1x= 4*np.pi/(3*Lx)
b1y= -4*np.pi/(3*pow(3,1/2)*Lx)
b2= 4*np.pi/(3*pow(3,1/2)*Ly)

def kx(m1):
	"this is the kx wave vector where mx = m1"
	return m1*b1x

def ky(m1,m2):
	"this is the ky wave vector where mx=m1 and my=m2"
	return m1*b1y + m2*b2
	
def fit(x):
	return Lx/Ly * x 

#now try to find the kx wave vectors that satisfy the conditions
#then I will know what values of m1 are good and then immediately find the m2 values
i=0
for m1 in range(int(-Lx/2), int(Lx/2), 1):
	if(kx(m1) >= -np.pi/pow(3,1/2) and kx(m1) <= np.pi/pow(3,1/2)):
		for m2 in range(int(-pow(Lx,2)/(2*Ly)), int(pow(Lx,2)/(2*Ly)), 1):
			if(ky(m1,m2) >= -np.pi/pow(3,1/2) and ky(m1,m2) <= np.pi/pow(3,1/2)):
				#print(m1,m2)
				#print(kx(m1),ky(m1,m2))
				#plt.scatter(m1,m2 ,50, color="red")
				i=i+1
				plt.scatter(kx(m1), ky(m1,m2), 50, color="red")
				
print(f'{Lx} {Ly} {i}')
		
plt.plot([-np.pi/np.sqrt(3),np.pi/np.sqrt(3),np.pi/np.sqrt(3),-np.pi/np.sqrt(3),-np.pi/np.sqrt(3)],[-np.pi/np.sqrt(3),-np.pi/np.sqrt(3),np.pi/np.sqrt(3),np.pi/np.sqrt(3),-np.pi/np.sqrt(3)],color="black")
#plt.plot(np.linspace(-Lx/2,Lx/2,2) , fit(np.linspace(-Lx/2,Lx/2,2)))
#plt.xlabel('$m_{1}$')
#plt.ylabel('$m_{2}$')
plt.xlabel('$k_{x}$')
plt.ylabel('$k_{y}$')
plt.show()

#for Lx=4, I got m1 = -1 to 1 and m2 = -1 to 2 for Lx=8, I got m1= -3 to 3 and m2 = -4 to 4, for Lx=12 I got m1= -5 to 5 and m2= -6 to 7
#for Lx=16, I got m1= -6 to 6 and m2= -9 to 9
#It seems like Lx effects the value of m1 by having the values be from -(Lx-1) to (Lx-1)
#Ly effects m2 by having it sweep from 
#sweep m1 from -Lx/2 to Lx/2 and sweep m2 from (Lx/Ly)*(-Lx/2) to (Lx/Ly)*(-Lx/2) 