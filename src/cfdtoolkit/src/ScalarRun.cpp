#include "ScalarRun.hpp"
#include "ScalarScheme.hpp"
#include "SemenovReconstruction.hpp"
#include <algorithm>
#include <cmath>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numeric>

namespace cfd {
namespace {
constexpr double pi=3.14159265358979323846;
double exactValue(const std::string& test,double x,double t) {
    if (test=="hopf") {
        double y=x;
        for (int k=0;k<20;++k) {
            const double f=0.5+0.25*std::sin(2*pi*y);
            const double delta=(y+t*f-x)/(1+t*0.5*pi*std::cos(2*pi*y));
            y-=delta;
            if (std::abs(delta)<1e-14) break;
        }
        return 0.5+0.25*std::sin(2*pi*y);
    }
    x-=t; x-=std::floor(x);
    if (test=="lin_sine" || test=="recon_sin") return std::sin(2*pi*x);
    if (x>0.1 && x<0.3) return 1;
    if (x>0.45 && x<0.95) return std::pow(std::sin(pi*(x-0.45)/0.5),2);
    return 0;
}
double mean(const std::string& test,double x,double dx,double t) {
    // Five-point Gauss-Legendre; integrate the step exactly by splitting at its edges.
    if (test=="adv_step" || test=="adv_sin2") {
        const double a=x-dx/2-t,b=x+dx/2-t;
        double integral=0;
        for (int period=static_cast<int>(std::floor(a));period<=static_cast<int>(std::floor(b));++period) {
            integral+=std::max(0.0,std::min(b,period+0.3)-std::max(a,period+0.1));
            const double l=std::max(a,period+0.45),r=std::min(b,period+0.95);
            if (r>l) {
                const auto primitive=[period](double z){return z/2-std::sin(4*pi*(z-period-0.45))/(8*pi);};
                integral+=primitive(r)-primitive(l);
            }
        }
        return integral/dx;
    }
    constexpr double nodes[]={0,0.5384693101056831,-0.5384693101056831,0.906179845938664,-0.906179845938664};
    constexpr double weights[]={0.568888888888889,0.478628670499366,0.478628670499366,0.236926885056189,0.236926885056189};
    double sum=0;
    for (int k=0;k<5;++k) sum+=weights[k]*exactValue(test,x+dx*nodes[k]/2,t);
    return sum/2;
}
double variation(const std::vector<double>& u) {
    double sum=std::abs(u.front()-u.back());
    for (std::size_t i=1;i<u.size();++i) sum+=std::abs(u[i]-u[i-1]);
    return sum;
}
}
ResultMetrics runScalar(const RunConfig& c) {
    namespace fs=std::filesystem;
    fs::create_directories(c.output);
    fs::remove(fs::path(c.output)/"run_info.txt");
    const auto destination=fs::absolute(fs::path(c.output)/"input.ini");
    if (fs::path(c.examInput).lexically_normal()!=destination.lexically_normal())
        fs::copy_file(c.examInput,destination,fs::copy_options::overwrite_existing);
    IO().effectiveConfiguration(c.output+"/effective_config.json",c);
    const int n=static_cast<int>(c.cells);
    const double dx=(c.xMax-c.xMin)/n;
    const auto center=[&](int i){return c.xMin+(i+0.5)*dx;};
    std::vector<double> u(n);
    for (int i=0;i<n;++i) u[i]=mean(c.caseName,center(i),dx,0);
    using Clock=std::chrono::steady_clock;
    const auto start=Clock::now();
    double t=0,tv=variation(u),growth=-1e300,passTime=0;
    std::size_t steps=0,passes=0;
    std::vector<double> slopes;
    if (c.caseName=="recon_sin") {
        slopes.resize(n);
        if (c.scheme.rfind("semenov_",0)==0) {
            auto r=semenovSlopes(u,true,c.scheme=="semenov_s0" ? "zero" :
                c.scheme=="semenov_vl" ? "vanleer" : "minmod",c.scheme=="semenov_sim");
            slopes=std::move(r.values);passes=r.passes;
        } else for (int i=0;i<n;++i) {
            const double a=u[i]-u[(i+n-1)%n],b=u[(i+1)%n]-u[i];
            // §15б.7: difference of reconstructed face averages.
            slopes[i]=c.scheme=="lin_third" ?
                (8*(u[(i+1)%n]-u[(i+n-1)%n])-(u[(i+2)%n]-u[(i+n-2)%n]))/12 :
                initialSlope(a,b,c.scheme=="lin_godunov" ? "zero" : c.scheme=="lin_vanleer" ? "vanleer" : "minmod");
        }
    } else while (t<c.endTime-1e-14) {
        const double speed=c.caseName=="hopf" ? *std::max_element(u.begin(),u.end()) : 1;
        const double dt=std::min(c.endTime-t,c.cfl*dx/speed);
        const auto before=Clock::now();
        passes+=scalarStep(u,c.scheme,dt/dx,c.caseName=="hopf",c.maccormackAlternate && steps%2).passes;
        passTime+=std::chrono::duration<double>(Clock::now()-before).count();
        const double newTv=variation(u);
        growth=std::max(growth,newTv-tv);tv=newTv;
        t+=dt;++steps;
    }
    const double seconds=std::chrono::duration<double>(Clock::now()-start).count();
    std::ofstream profile(c.output+"/profile_final.csv");
    profile<<std::setprecision(17)<<"x,u,u_exact,error\n";
    double l1=0,linf=0;
    for (int i=0;i<n;++i) {
        const double x=center(i),ref=mean(c.caseName,x,dx,t);
        double error=std::abs(u[i]-ref);
        if (!slopes.empty()) {
            error=0;
            if (std::abs(x-0.25)>dx/2 && std::abs(x-0.75)>dx/2)
                for (int k=0;k<=32;++k) {
                    const double offset=k/32.0-0.5;
                    error=std::max(error,std::abs(u[i]+offset*slopes[i]-exactValue(c.caseName,x+dx*offset,0)));
                }
        }
        const bool include=(c.caseName!="adv_step" || x<0.4) && (c.caseName!="adv_sin2" || x>0.4);
        if (include) {l1+=dx*error;linf=std::max(linf,error);}
        profile<<x<<','<<u[i]<<','<<ref<<','<<error<<'\n';
    }
    if (!profile) throw std::runtime_error("cannot write scalar profile");
    std::ofstream info(c.output+"/run_info.txt");
    info<<std::setprecision(17)<<"cpu_s="<<seconds<<"\nsteps="<<steps
        <<"\nL1="<<l1<<"\nLinf="<<linf<<"\npasses="<<passes<<"\nstep_s="<<passTime
        <<"\nTV_growth="<<(steps ? growth : 0)<<"\ncommit="<<CFD_GIT_COMMIT
        <<"\ncompiler="<<CFD_COMPILER<<"\nflags="<<CFD_BUILD_FLAGS<<'\n';
    if (!info) throw std::runtime_error("cannot write scalar metadata");
    ResultMetrics result;result.steps=steps;result.time=t;result.computeSeconds=seconds;result.outputDirectory=c.output;
    return result;
}
}
