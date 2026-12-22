#pragma once
#include <string>
#include <vector>
namespace cfd {
// Increments are in cell units, not derivatives.
struct LimitedSlopes {
    std::vector<double> values;
    int passes=0;
};
double initialSlope(double left,double right,const std::string& method);
LimitedSlopes semenovSlopes(const std::vector<double>& means,bool periodic,
                            const std::string& start,bool simultaneous);
}
