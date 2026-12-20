#pragma once
#include <cfd/physics/Physics.hpp>
#include <string>

namespace cfd {
class Initial {
public:
    Initial(std::string name, Primitive left = {}, Primitive right = {}, double split = 0.5);
    Conservative cellAverage(double leftEdge, double rightEdge, const Physics& physics) const;
    Primitive at(double x) const;
    std::string name() const;
    double split() const;
    Primitive leftState() const;
    Primitive rightState() const;
    bool isRiemann() const;
private:
    std::string name_;
    Primitive left_;
    Primitive right_;
    double split_;
};
}
