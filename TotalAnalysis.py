import numpy as np
import matplotlib.pyplot as plt

str='DataFile.dat'
strd='Comparison.data'
str2='BlockData.data'


Energy=np.loadtxt(str, usecols={1})
numOp=np.loadtxt(str, usecols={2})
numOpSqu=np.loadtxt(str, usecols={3})
WindingSquX=np.loadtxt(str, usecols={4})
WindingSquY=np.loadtxt(str, usecols={5})
WindingSquT=np.loadtxt(str, usecols={6})
XStiffness=np.loadtxt(str, usecols={7})
YStiffness=np.loadtxt(str, usecols={8})
ZStiffness=np.loadtxt(str, usecols={9})
#SpinSq=np.loadtxt(str, usecols={10})

#BnumOp=np.loadtxt(str2, usecols={1})
#BnumOpSqu=np.loadtxt(str2, usecols={2})
#BEnergy=np.loadtxt(str2, usecols={3})
#BWindingSquX=np.loadtxt(str2, usecols={4})
#BWindingSquY=np.loadtxt(str2, usecols={5})
#BWindingSquZ=np.loadtxt(str2, usecols={6})
#BWindingSquT=np.loadtxt(str2, usecols={7})
#BSpinSq=np.loadtxt(str2, usecols={8})
#iterate over all arrays to find average, then use that average to find standard deviation then divide that by average to find standard error %

energy=0
num=0
numSq=0
WSquX=0
WSquY=0
WSquZ=0
WSquT=0
XStiff=0
YStiff=0
ZStiff=0
spinSq=0
#Bnum=0
#BnumSq=0
#Benergy=0
#BWSquX=0
#BWSquY=0
#BWSquZ=0
#BWSquT=0
#BspinSq=0

energyError=0
numOpError=0
numSqError=0
WSquXError=0
WSquYError=0
WSquZError=0
WSquTError=0
XStiffError=0
YStiffError=0
ZStiffError=0
spinSqError=0
#BnumOpError=0
#BnumSqError=0
#BenergyError=0
#BWSquXError=0
#BWSquYError=0
#BWSquZError=0
#BWSquTError=0
#BspinSqError=0

for k in range(len(Energy)):
	energy+=float(Energy[k])
AveEnergy=energy/len(Energy)
print(AveEnergy)
for k in range(len(Energy)):
	energyError+=pow((float(Energy[k]) - AveEnergy),2)
energyError=pow(energyError,1/2)
energyError=energyError/pow((len(Energy)-1),1/2)
print(energyError)
print(" ")
for i in range(len(numOp)):
	num+=float(numOp[i])
AveNumOp=(num/len(numOp))
print(AveNumOp)
for i in range(len(numOp)):
	numOpError+=pow((float(numOp[i]) - AveNumOp),2)
numOpError=pow(numOpError,1/2)
numOpError=numOpError/pow(len(numOp)*(len(numOp)-1),1/2)
print(numOpError)
print(" ")
for j in range(len(numOp)):
	numSq+=float(numOpSqu[j])
AveNumOpSqu=(numSq/len(numOp))
print(AveNumOpSqu)
for j in range(len(numOp)):
	numSqError+=pow((float(numOpSqu[j]) - AveNumOpSqu),2)
numSqError=pow(numSqError,1/2)
numSqError=numSqError/pow(len(numOp)*(len(numOp)-1),1/2)
print(numSqError)
print(" ")
for l in range(len(numOp)):
	WSquX+=float(WindingSquX[l])
AveWSquX=WSquX/len(numOp)
print(AveWSquX)
for l in range(len(numOp)):
	WSquXError+=pow((float(WindingSquX[l]) - AveWSquX),2)
WSquXError=pow(WSquXError,1/2)
WSquXError=WSquXError/pow(len(numOp)*(len(numOp)-1),1/2)
print(WSquXError)
print(" ")
for m in range(len(numOp)):
	WSquY+=float(WindingSquY[m])
AveWSquY=WSquY/len(numOp)
print(AveWSquY)
for m in range(len(numOp)):
	WSquYError+=pow((float(WindingSquY[m]) - AveWSquY),2)
WSquYError=pow(WSquYError,1/2)
WSquYError=WSquYError/pow(len(numOp)*(len(numOp)-1),1/2)
print(WSquYError)
print(" ")
'''
for n in range(len(numOp)):
	WSquZ+=float(WindingSquZ[n])
AveWSquZ=WSquZ/len(numOp)
print(AveWSquZ)
for n in range(len(numOp)):
	WSquZError+=pow((float(WindingSquZ[n]) - AveWSquZ),2)
WSquZError=pow(WSquZError,1/2)
WSquZError=WSquZError/pow(len(numOp)*(len(numOp)-1),1/2)
print(WSquZError)
print(" ")
'''
for o in range(len(numOp)):
	WSquT+=float(WindingSquT[o])
AveWSquT=WSquT/len(numOp)
print(AveWSquT)
for o in range(len(numOp)):
	WSquTError+=pow((float(WindingSquT[o]) - AveWSquT),2)
WSquTError=pow(WSquTError,1/2)
WSquTError=WSquTError/pow(len(numOp)*(len(numOp)-1),1/2)
print(WSquTError)
print(" ")
for q in range(len(numOp)):
	XStiff+=float(XStiffness[q])	
AveXStiff=XStiff/len(numOp)
print(AveXStiff)
for q in range(len(numOp)):
	XStiffError+=pow((float(XStiffness[q]) - AveXStiff),2)
XStiffError=pow(XStiffError,1/2)
XStiffError=XStiffError/pow(len(numOp)*(len(numOp)-1),1/2)
print(XStiffError)
print(" ")
for r in range(len(numOp)):
	YStiff+=float(YStiffness[r])	
AveYStiff=YStiff/len(numOp)
print(AveYStiff)
for r in range(len(numOp)):
	YStiffError+=pow((float(YStiffness[r]) - AveYStiff),2)
YStiffError=pow(YStiffError,1/2)
YStiffError=YStiffError/pow(len(numOp)*(len(numOp)-1),1/2)
print(YStiffError)
print(" ")
for s in range(len(numOp)):
	ZStiff+=float(ZStiffness[s])	
AveZStiff=ZStiff/len(numOp)
print(AveZStiff)
for s in range(len(numOp)):
	ZStiffError+=pow((float(ZStiffness[s]) - AveZStiff),2)
ZStiffError=pow(ZStiffError,1/2)
ZStiffError=ZStiffError/pow(len(numOp)*(len(numOp)-1),1/2)
print(ZStiffError)
print(" ")
'''
for p in range(len(numOp)):
	spinSq+=float(SpinSq[p])	
AveSpinSq=spinSq/len(numOp)
print(AveSpinSq)
for p in range(len(numOp)):
	spinSqError+=pow((float(SpinSq[p]) - AveSpinSq),2)
spinSqError=pow(spinSqError,1/2)
spinSqError=spinSqError/pow(len(numOp)*(len(numOp)-1),1/2)
print(spinSqError)
'''



S=["Average NumOp", "Avg NumOpSqu", "Average Energy", "Average WSquX", "Average WSquY", "Average WSquZ", "Average WSquT", "Average SpinSqu"]
SE=["Std Error"]

file=open(strd,'a')
#file.write(S[0] SE[0] S[1] SE[0] S[2] SE[0] S[3] SE[0] S[4] SE[0] S[5] SE[0] S[6] SE[0] S[7] SE[0] S[8] SE[0] S[9] SE[0])
#file.write(f'{AveEnergy:.5f} {energyError:.5f} {AveNumOp:.5f} {numOpError:.5f} {AveNumOpSqu:.5f} {numSqError:.5f}  {AveWSquX:.5f}  {WSquXError:.5f} {AveWSquY:.5f}  {WSquYError:.5f} {AveWSquZ:.5f}  {WSquZError:.5f} {AveWSquT:.5f}  {WSquTError:.5f} {AveXStiff:.5f} {XStiffError:.5f} {AveYStiff:.5f} {YStiffError:.5f} {AveZStiff:.5f} {ZStiffError:.5f} {AveSpinSq:.5f} {spinSqError:.5f}\n')
file.write(f'{AveEnergy:.5f} {energyError:.5f} {AveNumOp:.5f} {numOpError:.5f} {AveNumOpSqu:.5f} {numSqError:.5f}  {AveWSquX:.5f}  {WSquXError:.5f} {AveWSquY:.5f}  {WSquYError:.5f} {AveWSquT:.5f}  {WSquTError:.5f} {AveXStiff:.5f} {XStiffError:.5f} {AveYStiff:.5f} {YStiffError:.5f} {AveZStiff:.5f} {ZStiffError:.5f}\n')
file.close()

#file1=open("Stiffness.data",'a')
#file1.write(f'{AveXStiff:.5f} {XStiffError:.5f} {AveYStiff:.5f} {YStiffError:.5f} {AveZStiff:.5f} {ZStiffError:.5f} \n')
#file1.close()



#ADD A STIFFNESS TERM THAT IS OUTPUTTED, LOOK IN ANDER'S FOR THE FORMULA (IF I REMEMBER RIGHT IT IS WSQU/BETA)
#page 156 in Ander's 








