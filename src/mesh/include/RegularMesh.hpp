#pragma once
#include <Mesh.hpp>

namespace cfd {
class RegularMesh final : public Mesh {
public:
    RegularMesh(double left, double right, int cells, int ghost = 2);
    double face(int i) const override;
    double dx(int i) const override;
    double dx() const override;
    void move(int i, double position) override;
private:
    double left_;
    double step_;
};
}
