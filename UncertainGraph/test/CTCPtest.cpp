#include "UncertainGraph.hpp"
#include <cassert>
#include "utils.hpp"
using namespace GraphNameSpace;

int main(int argc, char *argv[])
{
    auto g = readFromFile(argv[1]);
    g.topKTauCore(3,0.01);
    g.CTCP(4, 0.01);
    assert(auto_compare(g.vertices,{}));
    return 0;
}