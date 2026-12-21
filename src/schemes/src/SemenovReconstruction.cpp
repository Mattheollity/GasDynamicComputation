#include "SemenovReconstruction.hpp"
#include <algorithm>
#include <cmath>

namespace cfd {
double initialSlope(double a,double b,const std::string& method) {
    if (method=="zero" || a*b<=0) return 0;
    if (method=="vanleer") return 2*a*b/(a+b);
    if (method=="third") return (a+2*b)/3;
    return std::copysign(std::min(std::abs(a),std::abs(b)),a);
}
// CHECK: SEMENOV_LIMIT
// Adjacent reconstructed faces must preserve the order of the cell means:
// |s_i|+|s_(i+1)| <= 2|mean_(i+1)-mean_i|.
LimitedSlopes semenovSlopes(const std::vector<double>& q,bool periodic,
                            const std::string& start,bool simultaneous) {
    const int n=static_cast<int>(q.size());
    const auto index=[&](int i) {return periodic ? (i+n)%n : std::clamp(i,0,n-1);};
    LimitedSlopes result{std::vector<double>(n),0};
    auto& s=result.values;
    std::vector<double> left(n),right(n),next(n);
    for (int i=0;i<n;++i) {
        left[i]=q[i]-q[index(i-1)]; right[i]=q[index(i+1)]-q[i];
        s[i]=initialSlope(left[i],right[i],start);
    }
    const auto limit=[&](int i) {
        if (left[i]*right[i]<=0) return 0.0;
        const double bound=std::min(2*std::abs(left[i])-std::abs(s[index(i-1)]),
                                    2*std::abs(right[i])-std::abs(s[index(i+1)]));
        return std::copysign(std::max(0.0,bound),left[i]);
    };
    // Sequential sweeps increase feasible slopes; simultaneous sweeps
    // use half of the distance to the current bound to keep both faces ordered.
    constexpr int maxPasses=10000;
    for (int pass=0;pass<maxPasses;++pass) {
        double change=0,scale=0;
        for (int i=0;i<n;++i) {
            const double bound=limit(i);
            const double candidate=simultaneous ? 0.5*(s[i]+bound) : bound;
            change=std::max(change,std::abs(candidate-s[i]));
            scale=std::max(scale,std::abs(candidate));
            if (simultaneous) next[i]=candidate;
            else s[i]=candidate;
        }
        if (simultaneous) s.swap(next);
        ++result.passes;
        if (change<=1e-13*std::max(1.0,scale)) break;
    }
    return result;
}
}
