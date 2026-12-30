#include "lattice.h"

LATTICE::LATTICE(const PARAMS& params)
{
    std::cout << "Lattice started." << std::endl;
    if(params.L1<1 || params.L2<1 || params.L3<1)
    {//Checks if param site counts are positive in all dimensions, quits constructor if not valid ~Ethan
        cout << "Error: Lattice length is not valid in all dimensions!" << endl;
        return;
		//may also need to add a check for integer numbers as well -Rafael
    }
    //sets site lengths in all dimensions as given by param.dat ~Ethan
    this -> Lx = params.L1; //This assumes competent writing of the params file, i.e. L1_ and L2_ were filled in for a two dimensional lattice
    this -> Ly = params.L2; //rather than L1_ and L3_. ~Ethan
    this -> Lz = params.L3;
	this -> type = params.model; 
    //determines dimension of the lattice by checking how many of Lx/Ly/Lz are equal to 1 ~Ethan
    if(Lx*Ly*Lz==Lx || Lx*Ly*Lz==Ly || Lx*Ly*Lz==Lz) //checks if 2 dims are 1, if so 1D -Rafael
        this -> dim = 1;
    else if(Lx==1 || Ly==1 || Lz==1) //checks if any dim is 1, if so 2D -Rafael
        this -> dim = 2;
    else this -> dim = 3;
    this -> Nsite = Lx*Ly*Lz; //this generalizes to honeycomb (pretty sure)
	

    if(params.model == "SquareHeisenberg")//these are NOT generalizable to all lattices because... ~Ethan
    {
        this -> Nspin = Nsite; 
		this -> Cplg = params.cbond1;		//again assumes competent param writing, specifically that the first bond strength was filled in rather than a later one
		this -> Cplg2 = params.cbond2; 
		this -> NbondNN = Nspin*dim;    //assumes a square/cubic lattice structure ~Ethan		
		if(Cplg2==0)
		{
			this-> NbondNNN =0;
			std::cout << "cbond2 = 0, so NNN bonds are excluded to save computation" << std::endl;
		}
		else
		{			
			this -> NbondNNN = dim*Nspin;
			std::cout << "there are " << NbondNNN << " NNN bonds" << std::endl;
		}
        
        this -> Nbond = NbondNN + NbondNNN;

        
		this -> LxGeom = Lx;
		this -> LyGeom = Ly;
		this -> LzGeom = Lz; 
		
        Bond.assign(Nbond, std::vector<int>(2));       // This explicitly sizes the Bond, BondDir vectors.
        BondDir.assign(Nbond, std::vector<int>(dim));  // Otherwise their values won't set properly. ~Ethan 
		
        int site = 0; //starts tracking the site number. This will be iterated for each step of the following nested loop.
		
		//this is the - NN bond
		for(int k=0; k<Lz; k++)  //i,j,k represent the coordinates in 3-space of the site
			for(int j=0; j<Ly; j++) //the order these loops are nested should mean that Bond[site].at(0)=site for any site of the lattice.
				for(int i=0; i<Lx; i++) //this nested definition makes the notation for initializing Bond simpler ~Ethan
				{
					//initializes a bond in the +x direction starting at the current site
					Bond[site].at(0) = i + j*Lx + k*Ly*Lx; //is equal to site, but I think the behavior is clearer this way.
					Bond[site].at(1) =(i+1)%Lx + j*Lx + k*Ly*Lx; //as the first site, but +1 in the x direction, looping if necessary. (y and z will follow similarly) ~Ethan
					BondDir[site].at(0) = 1; //the bond points +1 in the x direction ~Ethan
					if(dim>1) //I don't see the harm in excluding this check, but also don't know what BondDir would be called for ~Ethan
						BondDir[site].at(1) = 0;
					if(dim>2)
						BondDir[site].at(2) = 0;
					Jcplg.push_back(Cplg);
					OpType.push_back(0);
					site++; 
				}
		
		//this is the | NN bond 
		if(dim > 1) //Then initialize a bond at the same starting site, in the y direction ~Ethan
		{
			for(int k=0; k<Lz; k++)         //i,j,k represent the coordinates in 3-space of the site
				for(int j=0; j<Ly; j++)     //the order these loops are nested should mean that Bond[site].at(0)=site for any site of the lattice.
					for(int i=0; i<Lx; i++) //this nested definition makes the notation for initializing Bond simpler ~Ethan
					{ 
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; //bond+NbondNNx guarantees that these y bonds will go after all the x bonds ~Ethan
						Bond[site].at(1) = i + ((j+1)%Ly)*Lx + k*Ly*Lx;
						BondDir[site].at(0) = 0;
						BondDir[site].at(1) = 1;
						if(dim>2)
							BondDir[site].at(2) = 0;
						Jcplg.push_back(Cplg);
						OpType.push_back(0);
						site++; 
					}
		}
		
		if(dim > 2) //Then initialize yet another bond from this site, in the z direction ~Ethan
		{
			for(int k=0; k<Lz; k++)         //i,j,k represent the coordinates in 3-space of the site
				for(int j=0; j<Ly; j++)     //the order these loops are nested should mean that Bond[site].at(0)=site for any site of the lattice.
					for(int i=0; i<Lx; i++) //this nested definition makes the notation for initializing Bond simpler ~Ethan
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx;
						Bond[site].at(1) = i + j*Lx + ((k+1)%Lz)*Ly*Lx;
						BondDir[site].at(0) = 0;
						BondDir[site].at(1) = 0;
						BondDir[site].at(2) = 1;
						Jcplg.push_back(Cplg);
						OpType.push_back(0);
						site++;
					}
		}				
		//this is the start of creating the NNN bonds
		if(Cplg2 != 0)
		{
			/*
			//this is the - NNN bond
			for(int k=0; k<Lz; k++)         
				for(int j=0; j<Ly; j++)    
					for(int i=0; i<Lx; i++)
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; //is equal to site, but I think the behavior is clearer this way.
						Bond[site].at(1) =(i+2)%Lx + j*Lx + k*Ly*Lx;
						BondDir[site].at(0) = 2; 
						BondDir[site].at(1) = 0;
						Jcplg.push_back(Cplg2);
						OpType.push_back(1);
						site++;
					}
			//this is the | NNN bond
			for(int k=0; k<Lz; k++)         
				for(int j=0; j<Ly; j++)    
					for(int i=0; i<Lx; i++)
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; 
						Bond[site].at(1) = i + ((j+2)%Ly)*Lx + k*Ly*Lx;
						BondDir[site].at(0) = 0;
						BondDir[site].at(1) = 2;
						Jcplg.push_back(Cplg2);
						OpType.push_back(1);
						site++; 
					}
		*/
			//this is the - NN + | NN NNN bond
			for(int k=0; k<Lz; k++)         
				for(int j=0; j<Ly; j++)     
					for(int i=0; i<Lx; i++)
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; 
						Bond[site].at(1) =(i+1)%Lx + ((j+1)%Ly)*Lx + k*Ly*Lx;
						BondDir[site].at(0) = 1;
						BondDir[site].at(1) = 1;
						Jcplg.push_back(Cplg2);
						OpType.push_back(1);
						site++;
					}
		/*
			//this is the | NN - - NN NNN bond
			for(int k=0; k<Lz; k++)         
				for(int j=0; j<Ly; j++)     
					for(int i=0; i<Lx; i++)
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; 
						Bond[site].at(1) =((i-1)+Lx)%Lx + ((j+1)%Ly)*Lx + k*Ly*Lx;
						BondDir[site].at(0) = -1;
						BondDir[site].at(1) = 1;
						Jcplg.push_back(Cplg2);
						OpType.push_back(1);
						site++;
					}
			
			for(int k=0; k<Lz; k++)         
				for(int j=0; j<Ly; j++)     
					for(int i=0; i<Lx; i++)
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; 
						Bond[site].at(1) =((i-1)+Lx)%Lx + (((j-1)+Ly)%Ly)*Lx + k*Ly*Lx;
						BondDir[site].at(0) = -1;
						BondDir[site].at(1) = -1;
						Jcplg.push_back(Cplg2);
						OpType.push_back(1);
						site++;
					}	
			*/		
			for(int k=0; k<Lz; k++)         
				for(int j=0; j<Ly; j++)     
					for(int i=0; i<Lx; i++)
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; 
						Bond[site].at(1) =(i+1)%Lx + (((j-1)+Ly)%Ly)*Lx + k*Ly*Lx;
						BondDir[site].at(0) = 1;
						BondDir[site].at(1) = -1;
						Jcplg.push_back(Cplg2);
						OpType.push_back(1);
						site++;
					}
		
		}
    }
	if(params.model == "Honeycomb")
	{
		
	
		if(dim==1)
		{
			cout << "Error: must be 2D or 3D for Honeycomb" << endl; 
			return;
		}
		if(Lx!=2*Ly) 
		{
			cout << "Lx must equal 2*Ly in order for this to work" << endl;
			return;
		}
		//does Ly need to be even? 
		this -> Cplg = params.cbond1;   //again assumes competent param writing
		this -> Cplg2= params.cbond2;
		
		this -> Nspin = Nsite;
		this -> NbondNN =  Nspin*(((dim*2.0)-1)/2); 
		std::cout << "NbondNN= " << NbondNN << std::endl;
		
		if(Cplg2==0)
		{
			this-> NbondNNN =0;
			std::cout << "NbondNNN= " <<  Nspin*(dim*3.0)/2 << std::endl;
			std::cout << "cbond2 = 0, so NNN bonds are excluded to save computation" << std::endl;
		}
		else
		{			
			this -> NbondNNN = Nspin*(dim*3.0)/2; //change this later when I figure it out
			std::cout << "NbondNNN= " <<  NbondNNN << std::endl;
		}
		this -> Nbond = NbondNN + NbondNNN;
		this -> LxGeom = Lx*3/2;
		this -> LyGeom = Ly*3;
		this -> LzGeom = Lz; //don't know if this is true
		Bond.assign(Nbond, std::vector<int>(2));       // This explicitly sets the sizes the Bond, BondDir vectors.
		BondDir.assign(Nbond, std::vector<int>(dim));
		/*
		this -> NbondNNx = Nspin;
		if(dim>1)
			this -> NbondNNy = Nspin;
		else this -> NbondNNy = 0;
		if(dim>2)
			this -> NbondNNz = Nspin;
		else this -> NbondNNz = 0;
		*/
		
		int site = 0; //starts tracking the site number. This will be iterated for each step of the following nested loop.
		for(int k=0; k<Lz; k++)   //these are the NN \ bonds
			for(int j=0; j<Ly; j++)     
				for(int i=0; i<Lx; i++) 
				{
					if((i%2==0 && j%2==0) || (i%2==1 && j%2==1))
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; //is equal to site, but I think the behavior is clearer this way.
						Bond[site].at(1) =(i+1)%Lx + j*Lx + k*Ly*Lx; 
						BondDir[site].at(0) = 2; 
						BondDir[site].at(1) = -1;
						Jcplg.push_back(Cplg);
						OpType.push_back(0);
						site++;
					}
					
				}
		for(int k=0; k<Lz; k++)  //these are the NN / bonds
			for(int j=0; j<Ly; j++)    
				for(int i=0; i<Lx; i++) 
				{
					if((i%2==1 && j%2==0) || (i%2==0 && j%2==1))
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; //is equal to site, but I think the behavior is clearer this way.
						Bond[site].at(1) =(i+1)%Lx + j*Lx + k*Ly*Lx; 
						BondDir[site].at(0) = 1;
						BondDir[site].at(1) = 1;
						Jcplg.push_back(Cplg);
						OpType.push_back(0);
						site++;
					}
				}
		for(int k=0; k<Lz; k++)   //these are the NN | bonds
			for(int j=0; j<Ly; j++) 
				for(int i=0; i<Lx; i++) 
				{
					if(j%2 == 1 && i%2 == 1 && j == Ly-1)
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx;
						Bond[site].at(1) = (i+Ly)%Lx + ((j+1)%Ly)*Lx + k*Ly*Lx;
						BondDir[site].at(0) = -1; 
						BondDir[site].at(1) = 2;
						Jcplg.push_back(Cplg);
						OpType.push_back(0);
						//this gives (0,1) in the squarized coordinates
						site++;
					}
					else if((j%2 == 1 && i%2 == 1) || (j%2 == 0 && i%2 == 0))
					{
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx;
						Bond[site].at(1) = i + ((j+1)%Ly)*Lx + k*Ly*Lx;
						BondDir[site].at(0) = -1;
						BondDir[site].at(1) = 2;
						Jcplg.push_back(Cplg);
						OpType.push_back(0);						
						//this gives (0,1) in the squarized coordinates
						site++;
					}
				}
		if(Cplg2!=0)
		{
			
			for(int k=0; k<Lz; k++)   //these are the / NNN bonds
				for(int j=0; j<Ly; j++) 
					for(int i=0; i<Lx; i++) 
					{ //for the / NNN bonds
						//'add' the two types of bonds that are used in the pathway to get to this bond 
						if(j == Ly-1) //boundary condition bonds
						{
							Bond[site].at(0) = i + j*Lx + k*Ly*Lx;
							Bond[site].at(1) = (i+1+Ly)%Lx + ((j+1)%Ly)*Lx + k*Ly*Lx;
							BondDir[site].at(0) = 0;
							BondDir[site].at(1) = 3;
							Jcplg.push_back(Cplg2);
							OpType.push_back(1);
							site++; 
						}
						else
						{
							Bond[site].at(0) = i + j*Lx + k*Ly*Lx;
							Bond[site].at(1) = (i+1)%Lx + ((j+1)%Ly)*Lx + k*Ly*Lx;
							BondDir[site].at(0) = 0;
							BondDir[site].at(1) = 3;
							Jcplg.push_back(Cplg2);
							OpType.push_back(1);
							site++; 
						}
					}
		
			for(int k=0; k<Lz; k++)   //these are the - NNN bonds 
				for(int j=0; j<Ly; j++) 
					for(int i=0; i<Lx; i++) 
					{ //for the / NNN bonds
						Bond[site].at(0) = i + j*Lx + k*Ly*Lx; 
						Bond[site].at(1) =(i+2)%Lx + j*Lx + k*Ly*Lx; 
						BondDir[site].at(0) = 3;
						BondDir[site].at(1) = 0;
						Jcplg.push_back(Cplg2);
						OpType.push_back(1);
						site++;
					}
		
			for(int k=0; k<Lz; k++)   //these are the \ NNN bonds 
				for(int j=0; j<Ly; j++) 
					for(int i=0; i<Lx; i++)
						if(j == Ly-1) //boundary condition bonds
						{
							Bond[site].at(0) = i + j*Lx + k*Ly*Lx;
							Bond[site].at(1) = (i-1+Ly)%Lx + ((j+1)%Ly)*Lx + k*Ly*Lx;
							BondDir[site].at(0) = -3;
							BondDir[site].at(1) = 3;
							Jcplg.push_back(Cplg2);
							OpType.push_back(1);
							site++;
						}
						else if(i == 0) //i realize this is the same equation as above but it is technically a different boundary condition so 
						{              // I want to seperate it
							Bond[site].at(0) = i + j*Lx + k*Ly*Lx;
							Bond[site].at(1) = (i+Lx-1) + ((j+1)%Ly)*Lx + k*Ly*Lx;
							BondDir[site].at(0) = -3;
							BondDir[site].at(1) = 3;
							Jcplg.push_back(Cplg2);
							OpType.push_back(1);
							site++;
						}
						else 
						{ 	
							Bond[site].at(0) = i + j*Lx + k*Ly*Lx;
							Bond[site].at(1) = i-1 + ((j+1)%Ly)*Lx + k*Ly*Lx;
							BondDir[site].at(0) = -3;
							BondDir[site].at(1) = 3;
							Jcplg.push_back(Cplg2);
							OpType.push_back(1);
							site++; 			
						}
		}
	}				
}
int LATTICE::latticespacer(int s0, int ds) const
{

	
	int x0 = s0%Lx; 
	int y0 = s0/Lx; 
	int dx = ds%Lx; 
	int dy = ds/Lx;
	int x1; 
	int y1;
	int s1;
	
	if(type == "SquareHeisenberg")
	{
		x1 = (x0 + dx)%Lx; // apply boundary conditions
		y1 = (y0 + dy)%Ly; // apply boundary conditions
		s1 = y1 * Lx + x1;
	}
	else if(type == "Honeycomb")
	{
		y1 = y0+dy; // apply boundary conditions (will need to be (y0+dy)%Ly 
		x1 = ((x0+dx)%Lx + (y1/Ly)*Ly)%Lx; // apply boundary conditions
		y1 = y1%Ly;
		s1 = y1*Lx + x1;
	}
	else
	{
		s1=0;
		std::cout << "invalid lattice type in param.dat" << std::endl;
	}
	return s1;
}

void LATTICE::print() const
{ 
    for(int i=0; i<Nbond; i++) //prints the Bond and BondDir vectors associated with each bond ~Ethan
    {
        cout << "(" << Bond[i][0] << "," << Bond[i][1] << ")\t";
        for(int j=1; j<dim; j++)
        {
            cout << "(" << BondDir[i][0] << "," << BondDir[i][j];
        }
        cout << ") \t";
		cout << OpType[i] << "\t" << Jcplg[i] << endl;
    }
	
}
