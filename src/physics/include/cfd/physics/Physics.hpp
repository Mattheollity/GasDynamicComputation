#pragma once
#include <cstddef>
#include <vector>

namespace cfd {
struct Primitive {
    double density = 0.0;
    double velocity = 0.0;
    double pressure = 0.0;
};

struct Conservative {
    double density = 0.0;
    double momentum = 0.0;
    double energy = 0.0;
};

struct CrossState {
    std::vector<double> positions;
    std::vector<double> velocities;
    std::vector<double> mass;
    std::vector<double> specificEnergy;
    double time = 0.0;
};

struct CrossSpatial {
    std::vector<double> acceleration;
    std::vector<double> pressure;
    std::vector<double> viscosity;
};

struct SimulationState {
    std::vector<double> density;
    std::vector<double> momentum;
    std::vector<double> energy;
    double time = 0.0;

    explicit SimulationState(std::size_t count = 0);
    std::size_t size() const;
    Conservative get(std::size_t index) const;
    void set(std::size_t index, Conservative value);
};

class Physics {
public:
    explicit Physics(double gamma);
    double gamma() const;
    double soundSpeed(Primitive state) const;
    double internalEnergy(Primitive state) const;
    double entropy(Primitive state) const;
    Conservative conserve(Primitive state) const;
    Primitive primitive(Conservative state) const;
    Conservative flux(Primitive state) const;
    bool positive(Primitive state) const;

private:
    double gamma_;
};
Conservative operator+(Conservative a, Conservative b);
Conservative operator-(Conservative a, Conservative b);
Conservative operator*(double factor, Conservative a);
}
