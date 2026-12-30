#ifndef _params_h
#define _params_h

#include <iostream>
#include <iomanip>
#include <sstream>
#include <fstream>
#include <ctime>
#include <cstdlib>

using std::string;
using std::cout;
using std::endl;
using std::setprecision;
using std::ifstream;
using std::cerr;

//Class to read in the simulation parameters from a file
class PARAMS
{
  private:
  void loadParams(std::string filename);
  
  public:
  int L1;
  int L2;
  int L3;
  double cbond1; // coupling bond 1 -- these are assigned depending on the model
  double cbond2; // coupling bond 2
  double cbond3; // coupling bond 3
  double Beta;  //the inverse temperature
  int EQL; //the number of equilibriation MC steps
  int binSize; //the number of production MC steps per bin
  int nBin; // # of Bins (for statistics)
  int Ncolor; // # of 'colors' that a spin can change into, N - 1 directional vector (2 would be for spin +/- 1/2
  long SEED;
  string model;
  string paramFilename;
	
	
  
  
  PARAMS(); //basic constructor 
  //PARAMS(string paramFilename); 
  
  PARAMS(string param_filename); // constructor that takes custom parameters filename
  
  
  
  void printParams() const;
      

}; //PARAMS

#endif
