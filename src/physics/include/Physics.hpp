#pragma once
#include <cstddef>
#include <stdexcept>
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

class IndexedArray {
public:
    IndexedArray() = default;
    IndexedArray(int count, int ghost)
        : ghost_(ghost) {
        if (count <= 0 || ghost < 0)
            throw std::invalid_argument("invalid array dimensions");
        data_.resize(static_cast<std::size_t>(count + 2 * ghost));
    }
    double& operator[](int index) { return data_.at(offset(index)); }
    const double& operator[](int index) const { return data_.at(offset(index)); }
    double& at(std::size_t index) { return data_.at(index); }
    const double& at(std::size_t index) const { return data_.at(index); }
    std::size_t size() const { return data_.size(); }
    bool empty() const { return data_.empty(); }
private:
    std::size_t offset(int index) const {
        const auto shifted = static_cast<long long>(index) + ghost_;
        if (shifted < 0 || static_cast<std::size_t>(shifted) >= data_.size())
            throw std::out_of_range("logical array index out of range");
        return static_cast<std::size_t>(shifted);
    }
    std::vector<double> data_;
    int ghost_ = 0;
};

struct SimulationState {
    IndexedArray density;
    IndexedArray momentum;
    IndexedArray energy;
    IndexedArray velocity;
    IndexedArray mass;
    IndexedArray internalEnergy;
    double time = 0.0;

    SimulationState(int cells, int ghost, bool lagrangian);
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
}
