#ifndef MCCORE_H
#define MCCORE_H

#include <vector>
#include "lattice.h"
#include "mt.hpp"

// Class declarations which define the
// Monte Carlo Steps
//
class MCCORE
{
  public:
    //relevant to most of the simulation
	int counter; //counts the equilibration number you are at (might delete later) (used to help know how many equilibration are necessary)
    int imagTime; //stores the number of imaginary time steps associated with the representation of the system
    int numOp; //the number of diagonal and off-diagonal operators currently affecting the world line
	int numOpNN; //the number of NN diagonal and off-diagonal operators currently affecting the world line
	int numOpNNN; //the number of NNN diagonal and off-diagonal operators currently affecting the world line
	double Energy; 
    //tracks measurement parameters during a sweep
    int windingX, windingY, windingZ, windingT; //store the winding numbers in each dimension during the current loop
    int windingSquX, windingSquY, windingSquZ, windingSquT; //store the sum of squares of winding numbers throughout the sweep's loop and alpha updates
    double spintotal; //stores the total of spins on every site, corrected to +-1/2 rather than 1 or 0
	
    //aggregates measurement parameters for each sweep in the bin
    double numOpMeasure; //the running counter used to average numOp over the measurement bin
    double numOpSquMeasure; //the running counter used to average numOp^2 over the measurement bin
    double windSquXMeasure, windSquYMeasure, windSquZMeasure, windSquTMeasure; //average the winding numbers over the measurement bin
    double spinSquMeasure; //aggregates the square of the average spin on the lattice, corrected to +-1/2
	double EnergyMeasure; //aggregates all the measurements of energy
	double SpinXStiffnessMeasure, SpinYStiffnessMeasure, SpinZStiffnessMeasure; //related to winding number, look at page 156 in Ander's 
	
    /* Constructor for MCCORE class. Doesn't need to do much aside from initializing the attributes to zero and assigning the input objects to the local pointers. */
    //MCCORE(MTRand& r, const PARAMS& p,const LATTICE& l, const FILEOPS& f);
	MCCORE(block::MT& r, const PARAMS& p, const LATTICE& l); 

    /*  The diagUpdate function chooses a time slice. If there is an operator on that slice, it rolls to remove that operator. If not, it chooses a random
        bond on that time slice, checks if a diagonal operator can be placed there, and if so rolls to add such an operator. */
    void diagUpdate();

    /* The loopUpdate function chooses an operator leg, rolls to flip the spin of that leg, and if so follows the loop on which that operator leg stands and
       flips all of that loop's spins.*/
    void loopUpdate();

    /* The updateAlpha function updates the spinOpType for all operators, updates the current spins vector, and updates the spin of all lattice entries
       without any operators acting on them. */
    void updateAlpha();

    /*  The equilibrate function runs sweeps without measuring for a while, adding more time slices whenever the number of operators nears the
        number of time slices. */
    void equilibrate();

    /* The measure function calculates various quantities of interest using the current state of the system and adds those measurements to the running tally
       stored in the variables like energy, energy2, magx, magx2, etc.  Later, these sums will be divided by the number of times measurements were taken. */
    void measure();

    /* Clears the values of the variables storing the measurements after they have been recorded to a file.  We compute our measurement averages several times
       throughout a simulation and save to a file so that we can perform error analysis on our results.  This is called "binning the data." */

    /* Updates the first, last and linkList vectors for a non-null operator. */
    void linkListHelper(int timeSlice);

	//checks that the number of operators does not exceed a set amount 
	void checkNumOp();

	void correlationfunction();
	
	//remove this when done 
	void writeconfig1(); 
	
	
	
    //void measure_clear();

    //void printspins();

    /* ---------------------------------------------------------------------------------------------------- */
    // Vectors to store data:

  /*Name:   spins
    Input:  site index
    Output: spin state
    Description:    Outputs the spin value on that site at the current timeSlice. For SU[2], this is either 0 or 1.
    Construction:   Defaulted on MCCORE construction.
                    Updated during diagUpdate, each time an off-diagonal operator is passed.
                    Updated during updateAlpha, since operators and spins have been modified in loopUpdate.
    Usage:          In diagUpdate, to determine whether a diagonal can be placed on the chosen bond.
                    In diagUpdate, to set the relevant entries of opVertex when a diagonal is placed.
                    Directly measured for spinTotal.
    Notes:          This vector should NOT be used during loopUpdate or updateAlpha (until modified in updateAlpha),
                    as it is not reflective of the simulation during these.*/
   vector<int> spins;

  /*Name:   spinOpType
    Input:  time slice
    Output: operator type
    Description:    Outputs the type of operator on a timeslice. (0:null, 1:diagonal, -1:off-diagonal)
    Construction:   Defaulted on MCCORE construction.
                    Resized during equilibration, when imagTime is being expanded.
                    Updated during diagUpdate, each time a diagonal operator is placed or removed.
                    Updated during updateAlpha, since operators and spins have been modified in loopUpdate.
    Usage:          In diagUpdate, to determine what actions can be taken for the time slice.
    Notes:          This vector should NOT be used during loopUpdate or updateAlpha (until modified in updateAlpha),
                    as it is not reflective of the simulation during these.*/
    vector<int> spinOpType;

  /*Name:   spinOpLoc
    Input:  time slice
    Output: bond index
    Description:    Outputs the bond on which the operator is placed for an input time slice. (-1 represents a null operator)
    Construction:   Defaulted on MCCORE construction.
                    Resized during equilibration, when imagTime is being expanded.
                    Updated during diagUpdate, each time a diagonal operator is placed or removed.
    Usage:          Various, almost always as a middleman to interface between a chosen timeSlice and the Bond or BondDir vectors.*/
    vector<int> spinOpLoc;

  /*Name:   opVertex
    Input:  operator leg
    Output: spin state
    Description:    Outputs the spin state of an input operator leg. Note that each operator has four legs, two on bottom and two on top. (-1 represents a null operator)
    Construction:   Defaulted on MCCORE construction.
                    Resized during equilibration, when imagTime is being expanded.
                    Updated in diagUpdate and loopUpdate, every single time the operators or spins are modified. Can always be considered up-to-date.
    Usage:          In diagUpdate, to modify the spins vector when an off-diagonal operator is passed.
                    In loopUpdate, to verify that an operator exists at the chosen leg.
                    In updateAlpha, to determine the type of operator at the chosen timeSlice.
                    In updateAlpha (with first), to reset the spins vector.*/
    vector<int> opVertex;

  /*Name:   linkList
    Input:  operator leg
    Output: operator leg
    Description:    By inputting an operator leg on the top/bottom side of an operator, outputs the operator leg directly above or below it (respectively) on that site. On the world line, you can imagine standing on that leg and jumping perpendicularly to the operator.
    Construction:   Throughout each sweep by linkListHelper, and at end of diagUpdate.
    Usage:          In loopUpdate to traverse loops.*/
    vector<int> linkList;

  /*Name:   legVisited
    Input:  operator leg
    Output: boolean answer
    Description:    Tells whether the inputted operator leg has been visited during the current sweep.
    Construction:   Reset at the beginning of loopUpdate, updating while traversing each loop.
    Usage:          in loopUpdate, determines when the current loop has been fully traversed.*/
    vector<bool> legVisited;

  /*Name:   first
    Input:  site index
    Output: operator leg
    Description:    Outputs the first operator leg that sits on the inputted site.
    Construction:   Reset at the beginning of diagUpdate. Constructed using linkListHelper.
    Usage:          At end of diagUpdate along with last, links loops crossing the top/bottom of the world line.
                    In updateAlpha (with opVertex), used to reset the spins vector.*/
    vector<int> first;

  /*Name:   last
    Input:  site index
    Output: operator leg
    Description:    Outputs the last operator leg that sits on the inputted site (as far as diagUpdate has progressed during the sweep).
    Construction:   Reset at the beginning of diagUpdate. Constructed using linkListHelper.
    Usage:          In linkListHelper, used to link the current operator leg with the previous leg that sits on the inputted site.
                    At end of diagUpdate along with first, links loops crossing the top/bottom of the world line.*/
    vector<int> last;
	

	/*Name: SR
	Input: Operator Leg
	Output: Operator Leg
	Description: Outputs the operator leg that the operator changes to 
	Construction: Created in MCCORE construction
	Usage: In the creation of LegMove so that it can be modified independently of LegMove's construction */
	/* [1,0,3,2] */
	vector<int> SR;
	/*Name: SC 
	Input: Operator Leg
	Output: Operator Leg
	Description: Outputs the operator leg that the operator changes to 
	Construction: Created in MCCORE construction
	Usage: In the creation of LegMove so that it can be modified independently of LegMove's construction */
	/* [3,2,1,0] */
	vector<int> SC;
	/*Name: LegMove
	Input: Current Bond & Operator Leg
	Output: Operator Leg
	Description: Outputs the operator leg that the operator changes to 
	Construction: Created in MCCORE construction
	Usage: In LoopUpdate to know what leg to go to operator */
	vector<vector<int> > LegMove; 
	/*Name: WindingVec 
	Input: Operator Leg
	Output: +/- 1
	Description: Outputs the direction of your winding 
	Construction: Created in MCCORE construction
	Usage: In loopUpdate to know what direction you are winding	*/
	vector<int> WindingVec; 
	/*Name: spinCorr
	Input: dx and dy 
	Output: correlation value of particular dx and dy 
	Description: Outputs the correlation value 
	Usage: In correlationfunction when calculating correlation values	*/
	vector<vector<int> > spinCorr;
	
	
  private:

    /* Local pointers to reference inputted objects. These objects are initialized in simpleMC and are passed to the constructor of MCCORE so that we can make
       use of them in this class. In the case of the LATTICE class, for example, we did not have to store the inputted PARAMS object as an attribute in LATTICE
       because all the work in LATTICE was done in the constructor. We could therefore just reference the name of the inputted argument to the constructor
       whenever we wanted something from the PARAMS object. Here, we have several other functions defined in the MCCORE class and we want each of them to
       have access to the three inputted objects. For that reason, we have to store references to them as attributes. We would like these variables to have
       the same behavior as the original ones defined in simpleMC.  For example, if we want to reference the L1_ attribute in the param object, we wish to
       just say param.L1_.  This means that we *must* use references for these variables and not pointers.  The trouble with doing things this way is that
       references, unlike points, must be initialized immediately when the constructor is called. You'll see how we accomplish this in mccore.cpp. */ 
	const PARAMS& param;
    const LATTICE& latt;
	
	decltype(block::MT(0).rand_int(0,1)) ranBond;
	decltype(block::MT(0).rand_int(0,1)) ranColor;
	decltype(block::MT(0).rand_int(0,1)) ranSite;
	decltype(block::MT(0).rand_real()) ranReal;	


	
};
#endif
