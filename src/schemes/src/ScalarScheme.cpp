#include "ScalarScheme.hpp"
#include "SemenovReconstruction.hpp"
#include <algorithm>
#include <cmath>

namespace cfd {
bool scalarTest(const std::string& t) {
    return t=="lin_sine" || t=="adv_step" || t=="adv_sin2" || t=="recon_sin" || t=="hopf";
}
bool scalarMethod(const std::string& s) {
    return s=="upwind" || s=="lax_friedrichs" || s=="lax_wendroff" ||
        s=="beam_warming" || s=="tvd_minmod" || s=="tvd_vanleer" ||
        s=="tvd_superbee" || s=="tvd_mc" || s=="lin_godunov" ||
        s=="lin_minmod" || s=="lin_vanleer" || s=="semenov_s0" ||
        s=="semenov_mm" || s=="semenov_vl" || s=="semenov_sim" ||
        s=="maccormack" || s=="maccormack_k0" || s=="lin_third";
}
namespace {
// CHECK: TVD_LIMITER
double slope(double a,double b,const std::string& method) {
    if (method=="lin_godunov") return 0;
    if (method=="lin_third") return (a+2*b)/3;
    if (a*b<=0) return 0;
    const double x=std::abs(a),y=std::abs(b);
    if (method=="tvd_superbee") return std::copysign(std::max(std::min(2*x,y),std::min(x,2*y)),a);
    if (method=="tvd_mc") return std::copysign(std::min({2*x,2*y,(x+y)/2}),a);
    return initialSlope(a,b,method=="lin_vanleer" || method=="tvd_vanleer" ? "vanleer" : "minmod");
}
}
ScalarStepInfo scalarStep(std::vector<double>& u,const std::string& method,double c,
                          bool hopf,bool backward) {
    const int n=static_cast<int>(u.size());
    const auto at=[n](int i){return (i+n)%n;};
    std::vector<double> next(n);
    ScalarStepInfo result;
    if (method=="maccormack" || method=="maccormack_k0") {
        const auto f=[hopf](double v){return hopf ? v*v/2 : v;};
        const int d=backward ? -1 : 1;
        std::vector<double> predicted(n);
        for (int i=0;i<n;++i) predicted[i]=u[i]-d*c*(f(u[at(i+d)])-f(u[i]));
        for (int i=0;i<n;++i)
            next[i]=0.5*(u[i]+predicted[i]-d*c*(f(predicted[i])-f(predicted[at(i-d)])));
    } else if (method=="upwind" || method=="lax_friedrichs" ||
               method=="lax_wendroff" || method=="beam_warming") {
        for (int i=0;i<n;++i) {
            const double a=u[at(i-1)], b=u[i], z=u[at(i+1)];
            // CHECK: LIN_UPWIND
            if (method=="upwind") next[i]=b-c*(b-a);
            // CHECK: LIN_LF
            else if (method=="lax_friedrichs") next[i]=(a+z)/2-c*(z-a)/2;
            // CHECK: LIN_LW
            else if (method=="lax_wendroff") next[i]=b-c*(z-a)/2+c*c*(z-2*b+a)/2;
            // CHECK: LIN_BW
            else next[i]=b-c*(3*b-4*a+u[at(i-2)])/2+c*c*(b-2*a+u[at(i-2)])/2;
        }
    } else {
        std::vector<double> s(n),flux(n);
        if (method.rfind("semenov_",0)==0) {
            auto reconstruction=semenovSlopes(u,true,method=="semenov_s0" ? "zero" :
                method=="semenov_vl" ? "vanleer" : "minmod",method=="semenov_sim");
            s=std::move(reconstruction.values);
            result.passes=reconstruction.passes;
        } else for (int i=0;i<n;++i) s[i]=slope(u[i]-u[at(i-1)],u[at(i+1)]-u[i],method);
        for (int i=0;i<n;++i) flux[i]=u[i]+0.5*(1-c)*s[i];
        for (int i=0;i<n;++i) next[i]=u[i]-c*(flux[i]-flux[at(i-1)]);
    }
    u.swap(next);
    return result;
}
}
