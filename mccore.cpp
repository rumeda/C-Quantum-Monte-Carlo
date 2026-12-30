#include "mccore.h"

MCCORE::MCCORE(block::MT& r, const PARAMS& p, const LATTICE& l): param(p), latt(l), ranBond(r.rand_int(0,l.Nbond-1)), ranColor(r.rand_int(0,p.Ncolor-1)), ranSite(r.rand_int(0,l.Nsite-1)), ranReal(r.rand_real())
{
    //initializes measurement parameters all to 0
	
    numOp = 0;
	numOpNN = 0;
	numOpNNN = 0; 
    windingX = 0;
    windingY = 0;
    windingZ = 0;
    windingT = 0;
    windingSquX = 0;
    windingSquY = 0;
    windingSquZ = 0;
    windingSquT = 0;
    spintotal = 0;
	Energy = 0; 
    //initializes the aggregators for measurement parameters to 0
    numOpMeasure = 0;
    numOpSquMeasure = 0;
    windSquXMeasure = 0;
    windSquYMeasure = 0;
    windSquZMeasure = 0;
    windSquTMeasure = 0;
    spinSquMeasure = 0;
	EnergyMeasure = 0; 

    //initializes the spins vector to zero
    spins.resize(latt.Nspin);
    for(int i=0; i<latt.Nspin; i++)
    {
        spins.at(i) = 0;//static_cast<int>(ran.randInt(1));
    }

    //Initializes imaginary time steps to 10, and defaults the operation types (no operator) and locations (none)
    imagTime = 10;
    spinOpType.assign(imagTime, 0); // vector.assign(n,m) gives vector n number of integers of value m (more info on cplusplus.com), 0=null -Rafael 
    spinOpLoc.assign(imagTime, -1); //-1 means null operator -Rafael
	std::cout << (latt.Nsite-1)%latt.Lx << " " << (latt.Nsite)/latt.Lx << std::endl;
	//spinCorr.assign((latt.Nsite-1)%latt.Lx, std::vector<int>((latt.Nsite)/latt.Lx));
	spinCorr.assign(latt.Lx, std::vector<int>(latt.Ly));

    opVertex.assign(4*imagTime, -1);  //-1 means null operator -Rafael 
	SR = {1,0,3,2};
	SC = {3,2,1,0};
	LegMove = {SR,SC}; 
	WindingVec = {1,-1};
	
	
	
}

void MCCORE::diagUpdate()
{
    //defaults the linkList, first and last vectors. We'll be rebuilding these each time we run the diagUpdate function.
    linkList.assign(4*imagTime, -1); //-1 means null operator -Rafael
    first.assign(spins.size(), -1); //-1 means null operator -Rafael (since # of sites = spins, the size of spins vector = sites) 
    last.assign(spins.size(), -1); //-1 means null operator -Rafael

    //also defaults the squares of the winding numbers. We'll be recounting these for each sweep.
    windingSquX = 0;
    windingSquY = 0;
    windingSquZ = 0;
    windingSquT = 0;

    //rolls for a time slice, then checks what type of operator is on that slice.
    for(int timeSliceSelect = 0; timeSliceSelect<imagTime; timeSliceSelect++)
    {
		//rolls a bond. Does this before if statement for good reason (see below)
        int bondSelect = ranBond();
		//if there is no operator on that time,
        if(spinOpType[timeSliceSelect]==0)
        {
            //if the two spins of that bond are the same you are allowed to add a diagonal operator
            if(spins[latt.Bond[bondSelect].at(0)]==spins[latt.Bond[bondSelect].at(1)])
            {
                //and if it rolls in favor of the new operator
				//added the latt.Jcplg(bondSelect) as an extra factor 
                if(ranReal() < param.Beta*latt.Jcplg[bondSelect]*latt.Nbond/(param.Ncolor*(imagTime - numOp))) //equation 265 in Ander Sandvik's -Rafael 
				{//will need to be updated for the NNN Jcplg and will know whether it is a NNN bond because of spinOpType
                    spinOpType[timeSliceSelect] = 1; //adds a diagonal operator on that bond -Rafael 
                    spinOpLoc[timeSliceSelect] = bondSelect; //tells you what bond the diagonal operator is on -Rafael 
					 
                    numOp += 1; //this keeps track of the number of operators -Rafael 
                    //numOpNN += 1 - latt.OpType[bondSelect]; //will be 1 when OpType = 0 and 0 when OpType = 1 
					//numOpNNN += latt.OpType[bondSelect]; //will be 1 when OpType = 1 and 0 when OpType = 0
                    for(int i=0; i<4; i++)
                        opVertex[4*timeSliceSelect+i] = spins[latt.Bond[bondSelect].at(0)];
						//sets the relevant entries of opVertex to reflect the spin of the bond
                    //calls on the helper function to update first, last, linkList vectors
                    linkListHelper(timeSliceSelect);
                }
            }
        }
        //if there is a diagonal operator on that time
        else if(spinOpType[timeSliceSelect]==1)
        {
			bondSelect = spinOpLoc[timeSliceSelect]; 
            //and if it rolls in favor of the operator's removal
            if(ranReal() < param.Ncolor*(imagTime - numOp + 1)/(param.Beta*latt.Jcplg[bondSelect]*latt.Nbond))
			{
                //removes the diagonal operator.
                spinOpType[timeSliceSelect] = 0; //changes it to null operator -Rafael 
                spinOpLoc[timeSliceSelect] = -1; //changes it to null operator -Rafael 
                numOp -= 1; //lowers the operator counter by one -Rafael 
				//numOpNN -= 1 - latt.OpType[bondSelect]; 
				//numOpNNN -= latt.OpType[bondSelect];
                //updates opVertex to reflect that there is no longer an operator on that time
                for(int i=0; i<4; i++)
                    opVertex[4*timeSliceSelect+i] = -1; //why isn't lingListHelper called after this? -Rafael 
														//answer: b/c linkList was zeroed out at beginning
            }
            else
            {
                //calls on the helper function to update first, last, linkList vectors 
				//but why since nothing was changed? -Rafael 
				//answer: because linkList was zeroed out at the beginning
                linkListHelper(timeSliceSelect);
            }
        }
        //if there is an off-diagonal operator at that time
        else if(spinOpType[timeSliceSelect]==-1)
        {
            //updates spins vector for the sites
            for(int i=0; i<2; i++)
            {
                spins[latt.Bond[spinOpLoc[timeSliceSelect]].at(i)] = opVertex[4*timeSliceSelect+2+i];
				//this makes the spin on 0 equal to the spin on 2 and the spin on 1 equal to the spin on 3 (1001 to 0101) 
            }
            //calls on the helper function to update first, last, linkList vectors
            linkListHelper(timeSliceSelect);

        }
    }

    //after running through all time steps, links the first and last operator legs on each spin in order to loop the world line
    for(int i=0; i<latt.Nspin; i++)
	{
        if(first[i] != -1)  //what exactly is this check for? -Rafael
		{
			linkList[first[i]] = last[i];
			linkList[last[i]] = first[i];
		}
	}
}

void MCCORE::loopUpdate()
{
    //default the boolean vector denoting whether an operator leg has yet been visited
    legVisited.assign(4*imagTime, 0);
	
    //cycles through all operator legs for which a non-null operator exists
    for(int startLeg=0; startLeg<4*imagTime; startLeg++)
	{
        if(legVisited[startLeg]==0 && opVertex[startLeg]!=-1) //legVisited=0 means not visited and opVertex[startLeg]!=-1 means anything but a null operator -Rafael
		{
			//defaults the winding values for the loop
			windingX = 0;
			windingY = 0;
			windingZ = 0;
			windingT = 0;

			//sets currentLeg, rolls for the new spin and starts nextMove on 0 (switch horizontally)
			int currentLeg = startLeg;  
			int newSpin = ranColor(); 
			int nextMove = 0;

			//proceeds through each operator leg until it comes back to an already-visited leg
			while(legVisited[currentLeg]==0) //while on an unvisited leg -Rafael
			{
				//updates the spin and flags the leg as visited, then
				opVertex[currentLeg] = newSpin; //opVertex holds the spin info of an operator leg, this sets the spin on the leg to newSpin -Rafael
				legVisited[currentLeg] = 1; //updates to show that you have visited this leg -Rafael 

				//determines the next leg to visit. If nextMove is 0 (switch horizontally)
				//vertex looks like this:
				//                                            2----3
				//											  |    |
				//											  0----1
				//And so if you arrive at leg 0, you need to move to leg 1; if you arrive at leg 2, you need to move to leg 3; and vice versa.
				//That's called a horizontal move or a switch and is indicated by nextMove=0.  After doing such a move, you're now ready to leave 
				//this vertex behind and head on to the next one. That's called a reverse and is indicated by nextMove=1. 
				if(nextMove==0)
				{
					
					//determines the time and bond in which the current leg is located
					int currentTime = currentLeg/4;//(currentLeg - (currentLeg%4))/4; //this is to find the bond index -Rafael 
					int currentBond = spinOpLoc[currentTime]; //spinOpLoc outputs bond index -Rafael
					//switches horizontally by swapping currentLeg in mod 2. Leg 0/2 will proceed to Leg 1/3, and vice-versa
					
					
					//Idea: to get rid of this check, all I will need to do is +=latt.BondDir[currentBond].at(0) * windingvec[currentLeg%2]
					//where windingvec = {1,-1), I don't know whether this will save run time or if it is even necessary but I am starting to like
					//matrices and vectors for some reason, also question: can you represent any if statement as a vector or matrix?  
					/*
					windingX += latt.BondDir[currentBond].at(0) * WindingVec[currentLeg%2];
					windingY += latt.BondDir[currentBond].at(1) * WindingVec[currentLeg%2];
						if(latt.dim>2)
							windingZ += latt.BondDir[currentBond].at(1) * WindingVec[currentLeg%2];
					currentLeg = LegMove[latt.OpType[currentBond]].at(currentLeg);
					*/	
					if(currentLeg%2==0) //finds the remainder of currentLeg/2, will output 1 if currentLeg is 1 or 3 and 0 if currentLeg is 0 or 2 -Rafael 
					{ //maybe can find a way to not have this check but will need to think 
						
						//increments the appropriate winding number/numbers according to the bond we just moved across
						windingX += latt.BondDir[currentBond].at(0); //BondDir stores the direction of the bonds -Rafael  
						windingY += latt.BondDir[currentBond].at(1);
						/*if(latt.dim>2)
							windingZ += latt.BondDir[currentBond].at(2);
						*/
						//then does the horizontal switch
						currentLeg = LegMove[latt.OpType[currentBond]].at(currentLeg%4) + 4*currentTime;
					}
					else
					{
						
						//Decrements the appropriate winding number/numbers according to the bond we just moved across, since we moved opposite the BondDir
						windingX -= latt.BondDir[currentBond].at(0);
						windingY -= latt.BondDir[currentBond].at(1);
						/*if(latt.dim>2)
							windingZ -= latt.BondDir[currentBond].at(2);
						*/
						//then does the horizontal switch
						currentLeg = LegMove[latt.OpType[currentBond]].at(currentLeg%4) + 4*currentTime; 
					}

					//updates nextMove to 1 (reverse)
					nextMove = 1;
				}

				else if(nextMove==1)  
				{
					
					if(linkList[currentLeg]<currentLeg && currentLeg%4>=2)
						windingT++;
					else if(linkList[currentLeg]>currentLeg && currentLeg%4<2)
						windingT--;

					//If nextMove is 1, reverses by using the linkList.
					currentLeg = linkList[currentLeg]; 
					//updates nextMove to 0 (switch horizontally)
					nextMove = 0;
				}
			}

		//aggregates winding square values from this loop
		windingSquX += windingX*windingX/(latt.LxGeom*latt.LxGeom);
		windingSquY += windingY*windingY/(latt.LyGeom*latt.LyGeom);
		//windingSquZ += windingZ*windingZ/(latt.LzGeom*latt.LzGeom);
		windingSquT += windingT*windingT;
		
		}
	}
}

void MCCORE::updateAlpha()
{
    //sets spinOpType based on the spins above and below each operator 
    for(int timeSlice=0; timeSlice<imagTime; timeSlice++)
    {
        if(opVertex[4*timeSlice]==-1) //if there is a null operator, then spinOpType is set to reflect that -Rafael
            spinOpType[timeSlice] = 0; //0:null
        else if(opVertex[4*timeSlice]==opVertex[4*timeSlice+2]) //if the spin is the same on 0&2 or 1&3, it is indicative of a diag operator -Rafael 
        {
            spinOpType[timeSlice] = 1; //1:diagonal
        }
        else //the only other option is an off-diagonal operator -Rafael 
        {
            spinOpType[timeSlice] = -1; //-1:off-diagonal
        }
    }

    //sets the spins vector. If operators use the site at all, adheres to the first spin (and increments windingSquT). If not, rolls the site's spin anew.
    for(int currentSite=0; currentSite<spins.size(); currentSite++)
    {
        if(first[currentSite] == -1)
        {
            windingSquT++;
            spins[currentSite] = ranColor();  //static_cast<int>(ran.randInt(1));
        }
        else
            spins[currentSite] = opVertex[first[currentSite]];
    }

    //counts up the spin of each site (also subtracting .5 from each site to correct to the model).
	//may need to subtract by (N-1)/2 so that spins goes from +(N-1)/2 to -(N-1)/2, therefore Ncolor will need to be even 
	//will need to change the analysis for this later on -Rafael
    /*spintotal = 0;
    for(int currentSite=0; currentSite<spins.size(); currentSite++)
    {
        spintotal += spins[currentSite]; //will need to change this for N spins maybe calculate mean and standard deviation
    }
    //the correction to +1/2 or -1/2
    spintotal -= .5*spins.size(); //will also need to change this for N spins 
	*/
	Energy = -numOp/(1*param.Beta*param.L1*param.L2); 
}

void MCCORE::measure()
{
    //simply aggregates the measurement counters
	counter++; 
	if(numOp>.7* this->imagTime)
	{
		std::cout << numOp << std::endl; 
		std::cout << "---------------------------------------" << std::endl;
		std::cout << "Too many operators during measurement phase, computation ceased" << std::endl; 
		std::cout << "Set equilibration to at least " << counter << " then try again" << std::endl; 
		std::cout << "---------------------------------------" << std::endl;
		writeconfig1(); 
		exit(1); 
	}
    numOpMeasure += (1.*numOp/param.binSize);
    numOpSquMeasure += (1.*(numOp*numOp)/param.binSize);
    windSquXMeasure += (1.*windingSquX/param.binSize);
    windSquYMeasure += (1.*windingSquY/param.binSize);
    //windSquZMeasure += (1.*windingSquZ/param.binSize);
    windSquTMeasure += (1.*windingSquT/param.binSize);
   // spinSquMeasure  += ((spintotal/spins.size())*(spintotal/spins.size())/param.binSize); //this may also need to be changed 
	EnergyMeasure += Energy/(1.*param.binSize); 
	SpinXStiffnessMeasure += windingSquX/(param.Beta*1.*param.binSize);
	SpinYStiffnessMeasure += windingSquY/(param.Beta*1.*param.binSize);
	correlationfunction(); //should I write another helper function that outputs all the data from this and use it in main after all data is gathered?
	//SpinZStiffnessMeasure += windingSquZ/(param.Beta*1.*param.binSize);
	/*
	for(int ds=0; ds<latt.Nsite-1; ds++)
	{
		std::cout << ds%latt.Lx << " " << ds/latt.Lx << " " << spinCorr[ds%latt.Lx].at(ds/latt.Lx) << std::endl; 
		
		//print out dx(aka ds%latt.Lx) and dy(aka ds/latt.Lx) then print out spinCorr[ds%latt.Lx].at(ds/latt.Lx) to another doc, but try 
		//out printing to screen 
		
	}
	*/
}

void MCCORE::linkListHelper(int timeSlice) //timeSlice is the imaginary time you are at when you call this function
{
    //determines the bond being updated.
    vector<int> curBond = latt.Bond[spinOpLoc[timeSlice]];
	 
    //for each spin, sets first if the spin has no operators up to that time. Otherwise, links the last operator on that spin to the current one
    for(int i=0; i<2; i++)
    {
        if(first[curBond.at(i)] == -1)
            first[curBond.at(i)] = 4*timeSlice+i;
        else
        {
            linkList[last[curBond.at(i)]] = 4*timeSlice+i;
            linkList[4*timeSlice+i] = last[curBond.at(i)];
        }

        //updates the last vector to the current operator
        last[curBond.at(i)] = 4*timeSlice+2+i;
    }
}
void MCCORE::checkNumOp()
{
	if(numOp>.7* this->imagTime)
	{
		int newImagTime = static_cast<int>(1.3*this->imagTime);
		std::cout <<"numOp = "<< numOp <<", imagTime = "<< static_cast<int>(this->imagTime) <<", Equilibration number = "<< counter << std::endl; 
        for(int j=0; j<newImagTime - this->imagTime; j++)
        {
            spinOpType.push_back(0);
            spinOpLoc.push_back(-1);
            for(int k=0; k<4; k++)
            {
                opVertex.push_back(-1);
                linkList.push_back(-1);
            }
        }
        this->imagTime = newImagTime;
        std::cout << "Time slices added. Now at " << imagTime << " time slices." << std::endl;
    }
}

void MCCORE::equilibrate()
{
	counter = 0; 
	for(int i=0; i<param.EQL; i++)
    {
        //inserts and removes diagonals, updates the loops, then
        diagUpdate();
        loopUpdate();
        updateAlpha();
		counter++;
		checkNumOp();
		/*
        if(numOp>.7* this->imagTime)
        {
            int newImagTime = static_cast<int>(1.3*this->imagTime);
			std::cout << "numOp = " << numOp << " and imagTime = " << static_cast<int>(this->imagTime) << std::endl;
            for(int j=0; j<newImagTime - this->imagTime; j++)
            {
                spinOpType.push_back(0);
                spinOpLoc.push_back(-1);
                for(int k=0; k<4; k++)
                {
                    opVertex.push_back(-1);
                    linkList.push_back(-1);
                }
            }
            this->imagTime = newImagTime;
            std::cout << "Equilibrated. Now at " << imagTime << " time slices." << std::endl;
        }
		*/
    }
    std::cout << "Equilibration complete. There are " << imagTime << " imaginary time steps." << std::endl;
    std::cout << "There are " << numOp << " non-null operators in the string." << std::endl;
	//writeconfig1(); 
}

void MCCORE::correlationfunction()
{
	int s0 = ranSite(); // choose a random site between 0 and Nsite-1
	//print(s0)
	int value;
	int s1; 
	for(int ds=0; ds<latt.Nsite; ds++)
	{
		s1 = latt.latticespacer(s0,ds); //unnecessary
		if(spins[s0]==spins[s1])  //if the spins are the same on the two sites, then add 1 to value, else add 0
		{
			value = 1;
		}			
		else
		{
			value = 0;
		}
		spinCorr[ds%latt.Lx].at(ds/latt.Lx) += value; 
	}
	
}


void MCCORE::writeconfig1()
{
    //creates a stream to output to the config filename, then begins to output...
    std::ofstream write("CheckInfo.conf");

    //the imaginary length, the number of active operators
    write << imagTime << endl
          << numOp << endl;

    //the present spins vector
    for(int i=0; i<latt.Nspin; i++)
         write << spins[i] << " ";
    write << endl;

    //the spinOpType vector
    for(int i=0; i<imagTime; i++)
        write << spinOpType[i] << " ";
    write << endl;

    //the spinOpLoc vector
    for(int i=0; i<imagTime; i++)
        write << spinOpLoc[i] << " ";
    write << endl;

    //and the opVertex vector.
    for(int i=0; i<imagTime; i++)
    {
        for(int k=0; k<4; k++)
            write << opVertex[4*i+k] << " ";
        write << endl;
    }
    write << endl;
}