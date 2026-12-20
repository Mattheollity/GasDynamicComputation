#pragma once
#include <cstddef>
#include <vector>

namespace cfd {
class Mesh {
public:
    explicit Mesh(std::vector<double> nodes, int ghost = 2);
    virtual ~Mesh() = default;
    virtual double face(int i) const;
    double center(int i) const;
    virtual double dx(int i) const;
    virtual double dx() const;
    virtual double left() const;
    virtual double right() const;
    int cells() const;
    int ghost() const;
    std::size_t first() const;
    std::size_t end() const;
    std::size_t total() const;
    virtual void move(int i, double position);
protected:
    Mesh(int cells, int ghost);
    std::vector<double> nodes_;
    int cells_;
    int ghost_;
};
}
