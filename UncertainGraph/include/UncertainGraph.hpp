#pragma once

#include <cstddef>
#include <unordered_set>
#include <unordered_map>
#include <istream>

struct Vertex
{
    using id_t = std::size_t;

    id_t const  id;
    std::size_t degree;

    Vertex(std::size_t const id) : id(id) { degree = 0; }
    Vertex(Vertex const &rhs) : id(rhs.id), degree(rhs.degree) {}
    Vertex(Vertex &&rhs) noexcept : id(rhs.id), degree(rhs.degree)
    {
        rhs.degree = 0;
    }

    bool operator==(Vertex const &rhs) const { return id == rhs.id; }
};

// struct Edge
// {
//     std::size_t const u;
//     std::size_t const v;
//     double const      prob;

//     Edge(std::size_t const u, std::size_t const v, double const prob) :
//         u(u), v(v), prob(prob)
//     {
//     }
//     Edge(Edge const &rhs) : u(rhs.u), v(rhs.v), prob(rhs.prob) {}
//     Edge(Edge &&rhs) noexcept : u(rhs.u), v(rhs.v), prob(rhs.prob) {}

//     bool operator==(Edge const &rhs) const { return u == rhs.u && v == rhs.v;
//     }
// };

struct Vertex_hash
{
    using id_t = Vertex::id_t;
    id_t operator()(Vertex const &v) const { return std::hash<id_t>()(v.id); }
};

struct UncertainGraph
{
    std::unordered_set<Vertex, Vertex_hash> vertices;
    std::unordered_map<Vertex, std::unordered_map<Vertex, double, Vertex_hash>,
                       Vertex_hash>
        edges;
};

std::istream &operator>>(std::istream &is, UncertainGraph &graph);