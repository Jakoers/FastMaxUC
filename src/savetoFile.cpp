#include "UncertainGraph.hpp"
#include "algo.hpp"

#include <iostream>
using std::cerr;
using std::cout;
using std::endl;

#include <ctime>

#include <string_view>
using std::string;
using std::string_view;

using namespace GraphNameSpace;

int main(int argc, char *argv[])
{
    if (argc == 1)
    {
        cerr << "need file name" << endl;
        return -1;
    }

    string_view inputFilename  = argv[1];
    string      outputFilename = argv[1];
    outputFilename.pop_back();
    auto it                = outputFilename.find('.');
    outputFilename[it + 1] = 'b';
    outputFilename[it + 2] = 'i';
    outputFilename[it + 3] = 'n';

    auto g = readFromFile(inputFilename);
    saveToFile(g, outputFilename);

    return 0;
}