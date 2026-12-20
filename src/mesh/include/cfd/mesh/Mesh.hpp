#pragma once
#include <cstddef>

namespace cfd {
class Mesh {
public:
    Mesh(double left, double right, std::size_t cells, std::size_t ghost = 2);
    double left() const;
    double right() const;
    double dx() const;
    double center(std::size_t index) const;
    double face(std::size_t index) const;
    std::size_t cells() const;
    std::size_t ghost() const;
    std::size_t first() const;
    std::size_t end() const;
    std::size_t total() const;
private:
    double left_;
    double right_;
    double dx_;
    std::size_t cells_;
    std::size_t ghost_;
};
}
