#include <RegularMesh.hpp>
#include <cmath>
#include <stdexcept>

namespace cfd {
RegularMesh::RegularMesh(double left, double right, int cells, int ghost)
    : Mesh(cells, ghost), left_(left), step_(0.0) {
    if (!std::isfinite(left) || !std::isfinite(right) || right <= left)
        throw std::invalid_argument("invalid regular mesh");
    step_ = (right - left) / cells;
}
double RegularMesh::face(int i) const {
    if (i < -ghost_ || i > cells_ + ghost_) throw std::out_of_range("invalid node index");
    return left_ + i * step_;
}
double RegularMesh::dx(int i) const {
    if (i < -ghost_ || i >= cells_ + ghost_) throw std::out_of_range("invalid cell index");
    return step_;
}
double RegularMesh::dx() const { return step_; }
void RegularMesh::move(int, double) { throw std::logic_error("cannot move regular mesh"); }
}
