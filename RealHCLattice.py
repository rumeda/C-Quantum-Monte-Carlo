import numpy as np

def fx(x):
	"A function that outputs the real space lattice point for x value"
	return x*3/2 
	
def fy(x,y):
	"A function that outputs the real space lattice point for y value"
	return (pow(3,1/2)+pow(3,1/2)/2)*y - (pow(3,1/2)/2)*((x+y)%2)

file = open("param.dat","r")
str1 = file.readline().strip()
x0=str1.split()
Lx=int(x0[0])
Ly=int(x0[1])
for y in range(0,Ly,1):
	for x in range(0,Lx,1):
		print(f'({x},{y}) -> ({fx(x)},{fy(x,y)})')
	
'''
if you are on an even y value, then you only have a spike downward from base value
if you are on an odd y value, then you only have spikes upward from base value

if you are on an even y value, the spike downward occurs on odd x values
if you are on an odd y value, the spike occurs on even y values (might be equilavent to the stuff below)

when at x=even, going up in y value from an even to an odd value increases the space by sqrt(3) but going up from an
odd y value to an even y value increases the space by 2*sqrt(3) (will know if x is even/odd by doing (site%Lx)%2 )

when at x=odd, going up in y-value from an even to an odd value increases the space by 2*sqrt(3) but going up from an
odd y-value to an even y-value increases the space by sqrt(3)

plan: 

need to use (x+y)%2 to know what sublattice the point I am looking at is on
all (x+y)'s that are odd are the bottom of points 
all (x+y)'s that are even are the tops of points 
the length it takes to go from the top of a hexagon to the top of an adjacent hexagon 
'''
