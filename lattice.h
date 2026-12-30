#ifndef _lattice_h
#define _lattice_h

#include "params.h"
#include <iomanip>
#include <vector>
#include <cmath>
using std::vector;

class LATTICE
{

 public:
	// Attributes needed for all lattice types
	int Nsite; // number of sites, which may be more than Nspin if there is not a spin on every site
	int Nspin; // number of spins

	/* As you'll see, the simplest non-trivial interactions between spins on a lattice involve two spins, usually close by, interacting with one another.
	   For this reason, it makes more sense to talk about the bonds of a given lattice rather than the individual sites.  In a typical Hamiltonian, the sum
	   will be over bonds, not sites. */
	int Nbond; // total # of bonds
	int NbondNN; // total # of nearest neighbor bonds
	int NbondNNN; // total # of next-nearest-neighbor bonds
	//maybe add NNN bonds for +slope and -slope? -Rafael

	/* The most generic models involve what are called isotropic interactions.  To give a concrete example, imagine the square lattice.  The Hamiltonian is
	   said to be isotropic if the interactions between two spins adjacent to one another along the x-axis have the same strength as the interactions between
	   two spins adjacent to one another along the y-axis.  Very interesting physics lives in isotropic models, but sometimes we are interested in looking at
	   anisotropic models and for that reason it helps to keep track of x-bonds, y-bonds, and potentially z-bonds separately. */
	// Attributes specific to square and cubic lattices
	int NbondNNx; // # of nearest-neighbor bonds in x
	int NbondNNy; // # of nearest-neighbor bonds in y
	int NbondNNz; // # of nearest-neighbor bonds in z;

	int Lx; // # of sites in the x-direction
	int Ly; // # of sites in the y-direction
	int Lz; // # of sites in the z-direction (set to 1 for 2D problem)
	double LxGeom; // this takes the geometry of the lattice into account so windingnumber can be calculated right
	double LyGeom; // this takes the geometry of the lattice into account so windingnumber can be calculated right
	double LzGeom; // this takes the geometry of the lattice into account so windingnumber can be calculated right
	int dim; // dimension of lattice (usually 2 or 3)
	double Cplg; // this is for cbond1
	double Cplg2; //this is for cbond2
	double zeta; // the value for staggered magnetizaton
	string type; 

	
	
	// Spin-Site Mapping (only needed when there isn't a spin on every site)
	vector<int> SpinToSite; // takes site index as an input and returns the corresponding spin index
	vector<int> SiteToSpin; // takes spin index as an input and returns the corresponding site index

	/*  C++ has a built-in means for storing arrays of any dimension and these can be used to great effect for what we'd think of as vectors or matrices.
		However, if one wants to have more natural control over vectors and be able to call a wider array of functions to manipulate vectors, then one might
		use the vector class (note that I imported the vector header at the top of this file).  The nice thing about vector objects is that you can still
		treat them like regular C++ arrays in most regards, but if you want to use the added functionality of the vector class, you can.  I suggest you read
		up on the vector class and learn about some of the attributes and functions defined therein. */

	/*  Here, Jcplg will eventually be initialized as a vector of length Nbond.  This allows us the flexibility to assign a different interaction strength to
		each and every bond in the lattice.  Of course, for any realistic model, one expects that there will only be a few different bond types, each with its
		own interaction strength and so the Jcplg vector will have a lot of repetition.  In fact, in an isotropic, nearest-neighbor model, there is only a single
		value of the coupling for the whole lattice. */

	vector <double> Jcplg; // stores the coupling values for each bond

	/*  Usually, constructing a list of sites (or spins) on a lattice is pretty straightforward, but since we are more concerned with the bonds on a lattice, .
		it makes sense to set up a structure that keeps track of which pairs of sites are involved in each bond.  For example, imagine a simple square lattice
		with the sites labeled as follows:

					6---7---8
					|   |   |
					3---4---5
					|   |   |
					0---1---2

	Assuming open boundary conditions (periodic boundary conditions are often chosen, but we'll go with open to keep things simple here), there are 12
	nearest-neighbor bonds.  Bond 0 might be said to contain sites 0 and 1, bond 1 might be said to contain sites 1 and 2, and so on.  The Bond attribute
	stores this information as a vector of vectors:
				0: (0,1)        6: (0,3)
				1: (1,2)        7: (1,4)
				2: (3,4)        8: (2,5)
				3: (4,5)        9: (3,6)
				4: (6,7)        10: (4,7)
				5: (7,8)        11: (5,8)
	 Note that I assigned Bonds 0-5 to be the x-bonds and bonds 6-11 to be the y-bonds.  I didn't *have* to do it this way, but however you set it up, there
	 should be some structure to it.  In an anisotropic model, sometimes it's useful to have all of one bond type grouped together in the Bond vector.

	 What if there were next-nearest-neighbor bonds as well?  I would usually add these on to the end.  In this case, there are twelve such bonds:
				12: (0,4)       16: (1,3)
				13: (1,5)       17: (2,4)
				14: (3,7)       18: (4,6)
				15: (4,8)       19: (5,7)
	 Again, purely by choice, I've put all the bonds with positive slopes first and all the bonds with negative slopes last.  Doesn't have to be that way.
	 Also, it should make no difference at all to the program in which order the two sites are listed for each bond (but see the BondDir vector below).

	 Finally, I should mention periodic boundary conditions since we'll mostly be using those.  If you're old school, like me, you might understand what I
	 mean if I call them "Mario Bros" boundary conditions, referring to the original arcade game.  In it, Mario and Luigi can walk off one side of the screen
	 and appear at the same vertical height but on the other side of the screen.  That's how we want our lattice to behave.  Technically, we can impose these
	 conditions on the x- or y-directions independently, but usually we'll do it for both.  Just for your own knowledge, there's also such a thing as anti-periodic
	 boundary conditions, which involves a sign flip taking place when the boundary is traversed.

	 If we had periodic boundary conditions in the lattice above, we'd also have nearest-neighbor bonds involving sites (0,2), (3,5), (6,8), (0,6), (1,7), and (2,8).
	 We'd have next-nearest-neighbor bonds involving sites (2,3), (5,6), (0,8), (0,5), (3,8), and (2,6).  Be sure to convince yourself that all this makes sense
	 so you'll know how to set up your Bond vector. */
	vector<vector<int> >Bond;
	
	
	/*  I'm not currently envisioning how or why we'd make use of a BondDir vector for our purposes, but it doesn't hurt to define one.  The idea is that for
		each bond added to the Bond vector above, there exists a vector, measured in units of the lattice spacing, that points from the first site specified
		in the bond to the second site specified in the bond.  So, for example, for bond 3 above the sites were (4,5) and so the BondDir would be (1,0): a vector
		that moves 1 unit in the x-direction and 0 units in the y-direction.  It turns out that because of the way I set up my bonds, all of bonds 0-5 defined
		above would have this same BondDir.  Similarly, bonds 6-11 would all have BondDir (0,1).  For the next-nearest-neighbor bonds, bonds 12-15 would have
		BondDir (1,1) while bonds 16-19 would have BondDir (-1,1).  Since direction matters here, the order in which the sites are assigned in the Bond vector
		*does* affect the way that the corresponding BondDir is defined.

	 Mostly, I'm asking that you set up this vector as practice.  I don't think we'll be using it. */
	//think about having a different BondDir for the square lattice since that does not need to  be a double
	vector<vector<int> >BondDir; // direction of bonds

	vector<vector<int> >nghbr; // This will be a vector of vectors that describes each neighbor to each bond site


	/* Constructor for the lattice class.  In order to create an object for a given class, one must define a constructor for that class.  The constructor
	   function always has the same name as the class and can take any number of arguments.  In fact, it is not uncommon to have multiple constructors for
	   the same class that each take different numbers of arguments.  For example, imagine you had a class called Circle.  Maybe you just want to create a
	   circle without having to think much about it so you have a constructor that doesn't take any arguments: Circle().  This function would create a Circle
	   object and assign some default values for its attributes, like radius 1 and color black or something like that.  If you wanted to put a bit more thought
	   into it, you could also have a constructor that takes the radius as an argument: Circle(int rad).  A call to this constructor would create a Circle object
	   AND assign the value rad to its radius attribute.  Then you could have a constructor that takes two arguments, the first for radius and the second for
	   color, and so on.  Do you think you could have another constructor that only takes a single argument, say, the color if that argument was inputted as a
	   string?

	In our case here, we want our LATTICE constructor to take a PARAMS object as an argument so that it will have access to all the input parameters, which it
	needs to set up the lattice. The keyword const tells C++ that this argument is a constant; that is, its attributes should not be modified within the LATTICE
	constructor.  After all, we wouldn't have any need to change the input parameters after they've been read in from param.dat.  The & after PARAMS denotes that
	this argument, param, is a pointer to a PARAMS object.  We always pass pointers to objects when they are used as arguments of functions.  So long as we have
	the pointer for an object, we know how to follow it to make use of that object.  Primitives, like int, char, double, etc., are *usually* passed explicitly
	unless you want to be able to modify them with the function into which they are entered as an argument.

	 Finally, note that we only declare the constructor here.  It doesn't actually get defined until we get to the .cpp file for the LATTICE class.
	 We didn't have two separate files like this for the PARAMS class and the reason is that PARAMS is sufficiently simple that it won't need to be
	 changed much or, if a change is necessary, it will be relatively easy to make.  The LATTICE class is sufficiently more complicated that we want to
	 separate out the structure of the class (list of attributes and functions) from the actual meat and potatoes of that structure, which will appear in
	 lattice.cpp. */
	 
	 
	/*Name:  OpType
	Input: bond index
	Output: type of operator (0:NN (SR) operator, 1:NNN (SC) operator)
	Description: Ouputs the operator type of that bond  
	Construction: Created during bond construction. 			  
	Usage: In LoopUpdate (mccore) to know how to traverse the loops correctly */
	vector<int> OpType;



	LATTICE(const PARAMS& param);  //takes all parameters as input

	/* It is often useful to be able to see a textual output of how our lattice is stored once it's set up.  This could be an ASCII drawing of the lattice
	or a dump of the contents of the Bond and BondDir vectors above.  It just depends what you want to see.  This print() function will be written to give
	us some useful information about how the lattice has been set up for debugging purposes. */
	int latticespacer(int s0, int ds) const; //input the site and displacement and it outputs the site at that point (maybe use the bond vector
	//or something?
	void print() const;   //debugger
	/*
 private:
	const PARAMS& params;
	*/
};

#endif
