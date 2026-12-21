#include "SemenovReconstruction.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cfd {
double initialSlope(double a,double b,const std::string& method) {
    if (method=="zero" || a*b<=0) return 0;
    if (method=="vanleer") return 2*a*b/(a+b);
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
    // §15б.7: zero and minmod are admissible, so one sweep suffices.
    // Van Leer can violate a shared face constraint; two sweeps suffice.
    if (!simultaneous) {
        const int count=start=="vanleer" ? 2 : 1;
        for (int pass=0;pass<count;++pass) {
            for (int i=0;i<n;++i) s[i]=limit(i);
            ++result.passes;
        }
        return result;
    }
    // (15б.8): all increments are changed simultaneously by half the distance.
    constexpr int maxPasses=10000;
    for (int pass=0;pass<maxPasses;++pass) {
        double change=0,scale=0;
        for (int i=0;i<n;++i) {
            next[i]=0.5*(s[i]+limit(i));
            change=std::max(change,std::abs(next[i]-s[i]));
            scale=std::max(scale,std::abs(next[i]));
        }
        s.swap(next);
        ++result.passes;
        if (change<=1e-13*std::max(1.0,scale)) return result;
    }
    throw std::runtime_error("simultaneous reconstruction did not converge");
}
}
