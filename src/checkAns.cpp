#include "UncertainGraph.hpp"

using namespace GraphNameSpace;
using std::vector;

#include <sstream>
#include <iostream>
#include <cmath>
using std::cerr;
using std::cout;
using std::endl;

using std::stringstream;

bool check(UncertainGraph const &g, vector<vID_t> const &ans, prob_t tau)
{
    auto cur = PROB1;
    int  n   = ans.size();
    for (auto i = 0; i < n; i++)
    {
        auto v = ans[i];
        for (auto j = i + 1; j < n; j++)
        {
            auto it = g.isNeighbor(v, ans[j]);
            if (!it) return false;
            cur *= (*it)->p;
        }
    }

    return cur >= tau;
}

vector<vID_t> readClique(char const *clique)
{
    vector<vID_t> ans;
    stringstream  ss(clique);
    vID_t         v;
    while (ss >> v) ans.push_back(v);
    return ans;
}

int main(int argc, char *argv[])
{
    if (argc < 4)
    {
        cout << "usage: " << argv[0] << " [file] [clique] [tau]" << endl;
        return -1;
    }

    auto   g   = readFromFile(argv[1]);
    auto   ans = readClique(argv[2]);
    prob_t tau = double2Prob(atof(argv[3]));
    cout << std::boolalpha << check(g, ans, tau) << endl;
}
