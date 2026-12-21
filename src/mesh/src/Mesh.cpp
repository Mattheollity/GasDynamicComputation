#include <Mesh.hpp>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace cfd {
Mesh::Mesh(int cells, int ghost) : cells_(cells), ghost_(ghost) {
    if (cells <= 0 || ghost < 0) throw std::invalid_argument("invalid mesh dimensions");
}
Mesh::Mesh(std::vector<double> nodes, int ghost)
    : Mesh(static_cast<int>(nodes.size()) - 2 * ghost - 1, ghost) {
    for (std::size_t i = 0; i < nodes.size(); ++i)
        if (!std::isfinite(nodes[i]) || (i && nodes[i] <= nodes[i-1]))
            throw std::invalid_argument("invalid mesh nodes");
    nodes_ = std::move(nodes);
}
double Mesh::face(int i) const {
    if (i < -ghost_ || i > cells_ + ghost_) throw std::out_of_range("invalid node index");
    return nodes_[static_cast<std::size_t>(i + ghost_)];
}
double Mesh::center(int i) const { return 0.5 * (face(i) + face(i+1)); }
double Mesh::dx(int i) const {
    if (i < -ghost_ || i >= cells_ + ghost_) throw std::out_of_range("invalid cell index");
    return face(i+1) - face(i);
}
double Mesh::dx() const { return dx(0); }
double Mesh::left() const { return face(0); }
double Mesh::right() const { return face(cells_); }
int Mesh::cells() const { return cells_; }
int Mesh::ghost() const { return ghost_; }
std::size_t Mesh::first() const { return static_cast<std::size_t>(ghost_); }
std::size_t Mesh::end() const { return static_cast<std::size_t>(ghost_ + cells_); }
std::size_t Mesh::total() const { return static_cast<std::size_t>(cells_ + 2*ghost_); }
void Mesh::move(int i, double position) {
    if (i < -ghost_ || i > cells_ + ghost_) throw std::out_of_range("invalid node index");
    if (!std::isfinite(position)) throw std::invalid_argument("invalid node coordinate");
    if (i > -ghost_ && position <= face(i-1)) throw std::invalid_argument("node crossing");
    if (i < cells_+ghost_ && position >= face(i+1)) throw std::invalid_argument("node crossing");
    nodes_[static_cast<std::size_t>(i+ghost_)] = position;
}
}
