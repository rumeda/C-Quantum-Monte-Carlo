#include "params.h"

//default constructor
PARAMS::PARAMS()
{
	string param_filename = "param.dat";
	loadParams(param_filename);  
 }
//constructor that takes a string so you can have different file names -Rafael 
PARAMS::PARAMS(string param_filename)
{
	loadParams(param_filename);
}
//private function to only be used in the cpp file (cannot be used in main) -Rafael
void PARAMS::loadParams(string param_filename)
{
	paramFilename = param_filename;
	ifstream paramdata(param_filename);

    if (!paramdata)
    {
        cerr << "Error: Could not load " << param_filename << " from data file" << endl;
		exit(1); 
        //return;
    }
	  
    paramdata >> L1;
    paramdata >> L2;
    paramdata >> L3;
    paramdata >> cbond1;
    paramdata >> cbond2;
    paramdata >> cbond3;
    paramdata >> Beta;
    paramdata >> EQL;
    paramdata >> binSize;
    paramdata >> nBin;
    paramdata >> SEED;
    paramdata >> model;
	paramdata >> Ncolor; 
	
}
//used to check variables are set right -Rafael
void PARAMS::printParams() const
{
	cout << "---------------------------------------" << endl;
    cout << "L1 = " << L1 << endl;
    cout << "L2 = " << L2 << endl;
    cout << "L3 = " << L3 << endl;
    cout << "cbond 1 = " << cbond1 << endl;
    cout << "cbond 2 = " << cbond2 << endl;
    cout << "cbond 3 = " << cbond3 << endl;
    cout << "Beta = " << Beta << endl;
    cout << "Equilibrium step number = " << EQL << endl;
    cout << "Number of steps per bin = " << binSize << endl;
    cout << "Number of bins = " << nBin << endl;
    cout << "Seed: " << SEED << endl;
    cout << "Model: " << model << endl;
	cout << "Colors: " << Ncolor << endl; 
    cout << "Parameter file name: " << paramFilename << endl;
    cout << "---------------------------------------" << endl;
}








