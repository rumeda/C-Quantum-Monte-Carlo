import numpy as np
import matplotlib.pyplot as plt

str='DataFile.dat'

str2='BlockData.data'



XStiffness=np.loadtxt(str, usecols={4})
YStiffness=np.loadtxt(str, usecols={5})
InvL=np.loadtxt(str, usecols={12})
Ncol=np.loadtxt(str, usecols={13})




InvLen=0
XStiff=0
YStiff=0
NColor=0




XStiffError=0
YStiffError=0


for q in range(len(XStiffness)):
	XStiff+=float(XStiffness[q])	
AveXStiff=XStiff/len(XStiffness)
print(AveXStiff)
for q in range(len(XStiffness)):
	XStiffError+=pow((float(XStiffness[q]) - AveXStiff),2)
XStiffError=pow(XStiffError,1/2)
XStiffError=XStiffError/pow(len(XStiffness)*(len(XStiffness)-1),1/2)
print(XStiffError)
print(" ")
for r in range(len(XStiffness)):
	YStiff+=float(YStiffness[r])	
AveYStiff=YStiff/len(XStiffness)
print(AveYStiff)
for r in range(len(XStiffness)):
	YStiffError+=pow((float(YStiffness[r]) - AveYStiff),2)
YStiffError=pow(YStiffError,1/2)
YStiffError=YStiffError/pow(len(XStiffness)*(len(XStiffness)-1),1/2)
print(YStiffError)
print(" ")
InvLen = InvL[0] *2 
Ncolor = Ncol[0]






file1=open("Stiffness.data",'a')
file1.write(f'{AveXStiff:.5f} {XStiffError:.5f} {AveYStiff:.5f} {YStiffError:.5f} {InvLen:.5f} {Ncolor:.0f} \n')
file1.close()



#ADD A STIFFNESS TERM THAT IS OUTPUTTED, LOOK IN ANDER'S FOR THE FORMULA (IF I REMEMBER RIGHT IT IS WSQU/BETA)
#page 156 in Ander's 




