#include "UncertainGraph.hpp"
#include "utils.hpp"

#include <iostream>

using namespace GraphNameSpace;

using std::cerr;
using std::cout;
using std::endl;

int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        cerr << "need file name" << endl;
        return -1;
    }
    Timer timer;
    // timer.start();
    auto g = readFromFile(argv[1]);
    timer.stop();
    // timer.start();
    cout << timer;
    cout << endl;

    return 0;
}
