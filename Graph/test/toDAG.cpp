#include "Graph.hpp"

using namespace GraphNameSpace;

#include <iostream>
#include <fstream>
#include <cassert>

using std::fstream;
using std::unordered_set;
using std::vector;

int main(int argc,char *argv[])
{
    if(argc == 1)
        return -1;
    auto f= fstream(argv[1],std::ios::in);
    auto g = buildFromFile(f);
    vector<GraphNameSpace::id_t> order{2,1,3,4,5,6,7,8};
    g.toDAG(order);
    assert(g.getVertexDegree(1)==3);
    assert(g.getVertexDegree(2)==3);
    assert(g.getVertexDegree(3)==2);
    assert(g.getVertexDegree(4)==4);
    assert(g.getVertexDegree(5)==3);
    assert(g.getVertexDegree(6)==2);
    assert(g.getVertexDegree(7)==1);
    assert(g.getVertexDegree(8)==0);
    return 0;
}