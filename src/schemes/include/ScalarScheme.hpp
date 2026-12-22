#pragma once
#include <string>
#include <vector>
namespace cfd {
bool scalarTest(const std::string& test);
bool scalarMethod(const std::string& scheme);
struct ScalarStepInfo { int passes=0; };
ScalarStepInfo scalarStep(std::vector<double>& u,const std::string& scheme,
                          double ratio,bool hopf,bool backward);
}
