#include "UncertainGraph.hpp"

#include <iostream>

using namespace GraphNameSpace;

using std::cout;
using std::cerr;
using std::endl;

int main(int argc, char *argv[])
{
    if(argc<2)
    {
        cerr << "need file name" << endl;
        return -1;
    }
    auto g = readFromFile(argv[1]);
    for(auto e:g.getVertexNeighbors(1))
    {
        cout << e.first << " " << e.second << endl;
    }
    return 0;
}