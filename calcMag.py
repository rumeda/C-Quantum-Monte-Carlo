#!/opt/local/bin/python
# This python script calculates staggered magnetization, Binder ratio, spin stiffness, and uniform susceptibility along with their errors

# calculates errors using bootstrapping

import os
import time
import datetime
import numpy
import sys

if len(sys.argv) != 2:
	sys.exit("please input: (1) dir name\n")
	
dir_name = str(sys.argv[1])

bip_type = 'mag'

os.system('rm '+dir_name+'/'+bip_type+' 2>/dev/null')

os.system('find `pwd`/'+dir_name+' -name *L*su*B*>tmp_'+bip_type)
f1array=sorted(open('tmp_'+bip_type, 'r').read().split())
N1=len(f1array)

N2=0

for i in range(N1):
# get the parameters from param.dat
	Lx=int(open(str(f1array[i])+'/param00.dat','r').read().split()[0])
	Ly=int(open(str(f1array[i])+'/param00.dat','r').read().split()[1])
	Lz=int(open(str(f1array[i])+'/param00.dat','r').read().split()[2])
	beta=float(open(str(f1array[i])+'/param00.dat','r').read().split()[8])
	J1=float(open(str(f1array[i])+'/param00.dat','r').read().split()[3])
	J2=float(open(str(f1array[i])+'/param00.dat','r').read().split()[4])
	J3=float(open(str(f1array[i])+'/param00.dat','r').read().split()[5])
	Q=float(open(str(f1array[i])+'/param00.dat','r').read().split()[6])
	R=float(open(str(f1array[i])+'/param00.dat','r').read().split()[7])
	suN=int(open(str(f1array[i])+'/param00.dat','r').read().split()[9])
	
	if(Lz==1):
		dim=2
	else:
		dim=3
	
	os.system('cd '+str(f1array[i])+'; cat *data > tmpd_'+bip_type+' 2>/dev/null;')

	if numpy.size(numpy.fromfile(f1array[i]+'/tmpd_'+bip_type))==0:
		print('skipping '+str(f1array[i]))
		continue #skip this value of i if data set is empty

	# main data file	
	data=numpy.loadtxt(f1array[i]+'/tmpd_'+bip_type)
	# if data has only one row it is a vector, make it into a matrix
	if(data.ndim==1):
		data2=data
		data=numpy.zeros((1,numpy.size(data)))
		data[0]=data2
	Nbin=numpy.size(data[:,0]);

	#stiffness x
	Nfkdt=100 # number of fake data sets
	fkdt_array=numpy.zeros(Nfkdt) # stores observables from each fake data set
	Nsize= numpy.size(data[:,3]); # number of measurements available
	for fkdt in range(0,Nfkdt):
		tmp_obs=0.0;
		for j in range(0,Nsize):
			rndx=numpy.random.randint(Nsize)
			if(dim==2):
				tmp_obs+= data[rndx,3]/(beta) #formula
			else:
				tmp_obs+= data[rndx,3]/(Lx*beta) #formula
		fkdt_array[fkdt]=tmp_obs/Nsize
	error = numpy.sqrt(numpy.var(fkdt_array))

	if(dim==2):
		scstx = numpy.mean(data[:,3])/(beta) 
	else:
		scstx = numpy.mean(data[:,3])/(Lx*beta) 
	err_scstx = (error)
	
	#stiffness y
	Nfkdt=100 # number of fake data sets
	fkdt_array=numpy.zeros(Nfkdt) # stores observables from each fake data set
	Nsize= numpy.size(data[:,4]); # number of measurements available
	for fkdt in range(0,Nfkdt):
		tmp_obs=0.0;
		for j in range(0,Nsize):
			rndx=numpy.random.randint(Nsize)
			if(dim==2):
				tmp_obs+= data[rndx,4]/(beta) #formula
			else:
				tmp_obs+= data[rndx,4]/(Ly*beta) #formula
		fkdt_array[fkdt]=tmp_obs/Nsize
	error = numpy.sqrt(numpy.var(fkdt_array))

	if(dim==2):
		scsty = numpy.mean(data[:,4])/(beta) 
	else:
		scsty = numpy.mean(data[:,4])/(Ly*beta)
	err_scsty = (error)

	#stiffness z
	Nfkdt=100 # number of fake data sets
	fkdt_array=numpy.zeros(Nfkdt) # stores observables from each fake data set
	Nsize= numpy.size(data[:,5]); # number of measurements available
	for fkdt in range(0,Nfkdt):
		tmp_obs=0.0;
		for j in range(0,Nsize):
			rndx=numpy.random.randint(Nsize)
			if(dim==2):
				tmp_obs+= data[rndx,5]/(beta) #formula
			else:
				tmp_obs+= data[rndx,5]/(Lz*beta) #formula
		fkdt_array[fkdt]=tmp_obs/Nsize
	error = numpy.sqrt(numpy.var(fkdt_array))

	if(dim==2):
		scstz = numpy.mean(data[:,5])/(beta) 
	else:
		scstz = numpy.mean(data[:,5])/(Lz*beta)
	err_scstz = (error)
	
	#susceptibility
	Nfkdt =100
	fkdt_array=numpy.zeros(Nfkdt)
	Nsize= numpy.size(data[:,6]);
	for fkdt in range(0,Nfkdt):
		tmp_obs=0.0;
		for j in range(0,Nsize):
			rndx=numpy.random.randint(Nsize)
			tmp_obs+= (data[rndx,6]) #formula
		fkdt_array[fkdt]=tmp_obs/Nsize
	error = numpy.sqrt(numpy.var(fkdt_array))
	scchi = numpy.mean(data[:,6])
	err_scchi = error

	#Qab*Qba equal time
#	Nfkdt =100
#	fkdt_array=numpy.zeros(Nfkdt)
#	Nsize= numpy.size(data[:,9]);
#	for fkdt in range(0,Nfkdt):
#		tmp_obs=0;
#		for j in range(0,Nsize):
#			rndx=numpy.random.randint(Nsize)
#			tmp_obs+= data[rndx,9] #formula
#		fkdt_array[fkdt]=tmp_obs/Nsize
#	error = numpy.sqrt(numpy.var(fkdt_array))
#	Qab2et = numpy.mean(data[:,9])
#	err_Qab2et=(error)
	
	#Qab*Qba zero frequency
	Nfkdt =100
	fkdt_array=numpy.zeros(Nfkdt)
	Nsize= numpy.size(data[:,8]);
	for fkdt in range(0,Nfkdt):
		tmp_obs=0.0;
		for j in range(0,Nsize):
			rndx=numpy.random.randint(Nsize)
			tmp_obs+= data[rndx,8] #formula
		fkdt_array[fkdt]=tmp_obs/Nsize
	error = numpy.sqrt(numpy.var(fkdt_array))
	Qab2zf = numpy.mean(data[:,8])
	err_Qab2zf=(error)

	#Binder ratio=(QabQbaQgdQdg)/(QabQba)^2 zero frequency
	Nfkdt =100
	fkdt_array=numpy.zeros(Nfkdt)
	Nsize= numpy.size(data[:,9]);
	for fkdt in range(0,Nfkdt):
		tmp_Q2=0.0;
		tmp_Q4=0.0;
		for j in range(0,Nsize):
			rndx=numpy.random.randint(Nsize)
			tmp_Q4+= data[rndx,9]
			tmp_Q2+= data[rndx,8]
		tmp_Q4=tmp_Q4/(1.0*Nsize)
		tmp_Q2=tmp_Q2/(1.0*Nsize)
		fkdt_array[fkdt]=tmp_Q4/(tmp_Q2*tmp_Q2)  #formula
	error = numpy.sqrt(numpy.var(fkdt_array))
	R2zf = numpy.mean(data[:,9])/(numpy.mean(data[:,8])*numpy.mean(data[:,8]))
	err_R2zf=(error)


	######## save to output
	
	outfile = open(dir_name+'/'+bip_type,'a')
	outfile.write('%d %d %d %d %.5f %.5f %.5f %.5f %.5f %.5f %.18f %.18f %.18f %.18f %.18f %.18f %.18f %.18f %.18f %.18f %.18f %.18f\n' % (suN,Lx,Ly,Lz,beta,J1,J2,J3,Q,R,scstx,err_scstx,scsty,err_scsty,scstz,err_scstz,scchi,err_scchi,Qab2zf,err_Qab2zf,R2zf,err_R2zf))
	outfile.close
	
	N2+=1
	
	os.system('cd '+str(f1array[i])+'; rm tmpd* 2>/dev/null;')
	
	print("Finished "+f1array[i])
	
#end				
