#include "UncertainGraph.hpp"

#include <iostream>

using std::cout;
using std::endl;

#include <unordered_set>

using std::unordered_set;

int main(int argc, char *argv[])
{
    unordered_set<Vertex, Vertex_hash> vertices;
    // Vertex v{0};
    vertices.insert({0});
    vertices.insert({1});
    cout << vertices.count(2);
    return 0;
}