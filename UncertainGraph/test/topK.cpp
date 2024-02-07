#include "UncertainGraph.hpp"
#include <iostream>
#include <fstream>
#include <cassert>

using std::fstream;

using std::cout;
using std::endl;

using namespace GraphNameSpace;

static bool unordered_set_compare(verticeSet_t s1, verticeSet_t s2)
{
    if (s1.size() != s2.size())
        return false;

    for (auto i : s1)
    {
        if (s2.find(i) == s2.end())
            return false;
    }
    return true;
}

void printSet(verticeSet_t s)
{
    for (auto v : s)
    {
        cout << v << " ";
    }
    cout << endl;
}

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto f = fstream(argv[1], std::ios::in);
    auto g = buildFromFile_uncertain(f);
    assert(g.topKProability(8, 3) == 0.9);
    g.toTopkTauCore(3, 0.81);
    // printSet(core);
    assert(unordered_set_compare(g.vertices, {4, 5, 6, 7, 8}));
    // g.induceByVertices(core);
    for (auto v : getDegeneracyOrder(g,0.81))
    {
        cout << v << " ";
    }
    cout << endl;
    return 0;
}