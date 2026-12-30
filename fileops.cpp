#include "fileops.h"

FILEOPS::FILEOPS(const PARAMS& p,const LATTICE& l, MCCORE& m): param(p), latt(l), mc(m)
{   //the constructor gives Fileops access to the other objects, sets the filenames, and opens an output stream to the data file.

    //As of now, the filenames are set based on the system size and value of beta.
    std::stringstream ss;
    ss << "size" << param.L1 << "beta" << param.Beta << "Ncolor" << param.Ncolor; 
    fname = ss.str();
    fname += ".conf";
    dname = ss.str();
    dname += ".dat";
	
    binNum=0;
    clockStart = clock();
    //data.open(dname.c_str(),std::ofstream::app);
}

void FILEOPS::writeconfig()
{
    //creates a stream to output to the config filename, then begins to output...
    std::ofstream write(fname.c_str());

	
    //the imaginary length, the number of active operators
    write << mc.imagTime << endl
          << mc.numOp << endl;

    //the present spins vector
    for(int i=0; i<latt.Nspin; i++)
         write << mc.spins[i] << " ";
    write << endl;

    //the spinOpType vector
    for(int i=0; i<mc.imagTime; i++)
        write << mc.spinOpType[i] << " ";
    write << endl;

    //the spinOpLoc vector
    for(int i=0; i<mc.imagTime; i++)
        write << mc.spinOpLoc[i] << " ";
    write << endl << endl;

    //and the opVertex vector.
    for(int i=0; i<mc.imagTime; i++)
    {
        for(int k=0; k<4; k++)
            write << mc.opVertex[4*i+k] << " ";
        write << endl;
    }
    write << endl;

    //This represents everything that would need to be "loaded in" dependent on the rolls taken before, since the lattice and parameters are static.
}

void FILEOPS::readconfig()
{
    std::ifstream reader(fname.c_str());

    if (!reader)
    {
        std::cerr << "Error: Could not load configuration from data file!" << endl;
        return;
    }

    reader >> mc.imagTime;
    reader >> mc.numOp;
    mc.spinOpType.resize(mc.imagTime);
    mc.spinOpLoc.resize(mc.imagTime);
    mc.opVertex.resize(4*mc.imagTime);
    for(int i=0; i<latt.Nspin; i++)
        reader >> mc.spins[i];
    for(int i=0; i<mc.imagTime; i++)
        reader >> mc.spinOpType[i];
    for(int i=0; i<mc.imagTime; i++)
        reader >> mc.spinOpLoc[i];
    for(int i=0; i<4*mc.imagTime; i++)
        reader >> mc.opVertex[i];
}

void FILEOPS::writedata()
{
    //calculates the timer
    clockNow = clock();

    //data.open(dname.c_str(),std::ofstream::app);
	data.open("DataFile.dat",std::ofstream::app);
    //outputs a line with: bin index (Started from 1 for readability), numOp, numOp^2, CPU time
    data << setprecision(8)
         << binNum + 1         << "\t"
		 << mc.EnergyMeasure   << "\t"
         << mc.numOpMeasure  << "\t"
		 << mc.numOpSquMeasure << "\t" 
		 << mc.windSquXMeasure << "\t" "\t"
         << mc.windSquYMeasure << "\t" "\t"
         << /*mc.windSquZMeasure*/ 0  << "\t" "\t"
         << mc.windSquTMeasure << "\t" "\t"
		 << mc.SpinXStiffnessMeasure << "\t" "\t" 
		 << mc.SpinYStiffnessMeasure << "\t" "\t"
		 << mc.SpinZStiffnessMeasure << "\t" "\t" "\t"
         << /*mc.spinSquMeasure*/ 0  << "\t"
		 << 1.0/param.L2 << "\t"
		 << param.Ncolor << "\t" << endl;
        // << (clockNow - clockStart)*1./CLOCKS_PER_SEC << endl;
    data.close();
	//E=number of operators / beta 
    //zeros all the measure functions
	data.open("Correlation.dat",std::ofstream::app);
	
	for(int ds=0; ds<latt.Nsite; ds++)
	{
		data << setprecision(8) << ds%latt.Lx << " " << ds/latt.Lx << " " << (mc.spinCorr.at(ds%latt.Lx).at(ds/latt.Lx)*1.)/param.binSize << std::endl; 
	}
	data << endl;
	data.close();
    mc.numOpMeasure    = 0;
    mc.numOpSquMeasure = 0;
    mc.windSquXMeasure = 0;
    mc.windSquYMeasure = 0;
    //mc.windSquZMeasure = 0;
    mc.windSquTMeasure = 0;
    //mc.spinSquMeasure  = 0;
	mc.EnergyMeasure = 0; 
	mc.SpinXStiffnessMeasure = 0;
	mc.SpinYStiffnessMeasure = 0;
	mc.SpinZStiffnessMeasure =0;
	
	for(int ds=0; ds<latt.Nsite; ds++)
	{
		mc.spinCorr.at(ds%latt.Lx).at(ds/latt.Lx) = 0; 
	}
	
	
}
/* will also need to put this is .h file as well 
void FILEOPS::doloops()
{
	while(binNum<param.nBin)
    {
        for(int runNum=0; runNum<param.binSize; runNum++)
        {
            mc.diagUpdate();
            mc.loopUpdate();
            mc.updateAlpha();
            mc.measure();
        }
    writedata();
    binNum++;
    }
}
*/