#include <Mesh.hpp>
#include <RegularMesh.hpp>
#include <cmath>
#include <stdexcept>
#include <vector>
int main() {
    cfd::RegularMesh regular(0.0, 1.0, 10, 2);
    const cfd::Mesh& base = regular;
    if (std::abs(base.face(-2) + 0.2) > 1e-12 || std::abs(base.face(10) - 1.0) > 1e-12) return 1;
    if (std::abs(base.center(0) - 0.05) > 1e-12 || std::abs(base.dx(9) - 0.1) > 1e-12) return 2;
    try { regular.move(0, 0.01); return 3; } catch (const std::logic_error&) {}
    std::vector<double> nodes;
    for (int i=-2; i<=12; ++i) nodes.push_back(0.1*i);
    cfd::Mesh moving(nodes, 2);
    moving.move(5, 0.53);
    if (std::abs(moving.dx(4)-0.13) > 1e-12 || std::abs(moving.dx(5)-0.07) > 1e-12) return 4;
    try { moving.move(5, 0.61); return 5; } catch (const std::invalid_argument&) {}
    return 0;
}
