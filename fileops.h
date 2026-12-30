#ifndef FILEOPS_H
#define FILEOPS_H

#include "lattice.h"
#include "mccore.h"
#include "params.h"

// Class declarations which define file
// names and operators for reading/writing
//
class FILEOPS
{
  public:
    /* This file will be used to store the configuration of the system after each bin completes.  For now, the configuration is just the spins vector. */
   string fname;  //configuration file

    /* This file will be used to store the measurement data.  Have it store energy, energy2, magz, and magz2 all on one line for each bin, then go to the
       next line. */
   string dname;  //data file

   std::ofstream data;
   int binNum;
   clock_t clockStart,
           clockNow;

   FILEOPS(const PARAMS& p, const LATTICE& l, MCCORE& m);
   void writeconfig(); // writes the current configuration to a file
   void readconfig(); // reads a configuration from a file (later)
   void writedata(); // write the data to a file


  private:
   const PARAMS& param;
   const LATTICE& latt;
	MCCORE& mc;

};

#endif
