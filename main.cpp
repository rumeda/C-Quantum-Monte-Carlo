#include "params.h"
#include "lattice.h"
#include "mccore.h"
#include "fileops.h"

int main(int argv, char** argc)
{
    PARAMS param("param.dat"); 
	param.printParams(); 
    LATTICE latt(param); 
	block::MT ran(param.SEED);
    MCCORE core(ran, param, latt);
    FILEOPS file(param, latt, core);
	
	latt.print();
	//file.writeconfig();
	
    if(param.EQL>0)
	{
        core.equilibrate();
		file.writeconfig();
	}
    //If the indicated number of steps is negative, load the config file and continue to equilibrate it for the number of steps.
    else if(param.EQL<0)
    {
        file.readconfig();
        param.EQL*=-1;
        core.equilibrate();
		file.writeconfig();
    }
    //If the indicated number is 0, load the config file but don't equilibrate at all.
    else
	{
        file.readconfig();
	}
	
	
    while(file.binNum<param.nBin)
    {
        for(int runNum=0; runNum<param.binSize; runNum++)
        {
            core.diagUpdate();
            core.loopUpdate();
            core.updateAlpha();
            core.measure();
        } 
    file.writedata();
    file.binNum++;
	file.writeconfig();
    }
    //file.writeconfig();
	
}
