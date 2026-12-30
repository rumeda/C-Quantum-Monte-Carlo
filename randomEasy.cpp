#include <cstdlib>
#include <iostream>
#include <functional>
#include <algorithm>
#include "mt.hpp"

int main(int argc, char** argv)
{
    block::MT ran;
  //  auto rand_int = ran.rand_int(1,6);
  //  auto rand_real = ran.rand_real();
    
  //  std::cout << rand_int() << std::endl;
  //  std::cout << rand_real() << std::endl;
	
	if(ran.rand_real() < 0.50)
	{
		std::cout << "bigger" << std::endl;
	}
	else
		std::cout << "smaller" << std::endl;
	
    return EXIT_SUCCESS;
}
