#include "CrossScheme.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
namespace cfd {
CrossScheme::CrossScheme(const Physics& physics, const Riemann& riemann,
    double linear, double quadratic, bool fixedEnds, bool periodic, std::string energyForm)
    : Scheme(physics,riemann),linear_(linear),quadratic_(quadratic),fixedEnds_(fixedEnds),periodic_(periodic),energyForm_(std::move(energyForm)) {
    if (!std::isfinite(linear) || !std::isfinite(quadratic) || linear<0 || quadratic<0)
        throw std::invalid_argument("invalid viscosity");
}
double CrossScheme::stableDt(const Mesh& mesh, const SimulationState& s, double cfl) const {
    double dt=1e300;
    for(int i=0;i<mesh.cells();++i) {
        double width=mesh.dx(i),energy=s.internalEnergy[i];
        double sound=std::sqrt(physics_.gamma()*(physics_.gamma()-1)*energy);
        double compression=std::max(0.0,s.velocity[i]-s.velocity[i+1]);
        double speed=sound*(1+linear_)+2*quadratic_*compression;
        if(width<=0 || energy<=0 || !std::isfinite(speed) || speed<=0)
            throw std::domain_error("invalid Lagrangian CFL");
        dt=std::min(dt,cfl*width/speed);
    }
    return dt;
}
// CHECK: CROSS_STEP
void CrossScheme::evaluate(Step& step) const {
    Mesh& mesh=step.mesh;
    SimulationState& s=step.state;
    int n=mesh.cells();
    double dt=step.dt;
    std::vector<double> pressure(n),viscosity(n),acc(n+1,0.0);
    auto spatial=[&](std::vector<double>& p,std::vector<double>& q,std::vector<double>& a){
        for(int i=0;i<n;++i){
            double width=mesh.dx(i),mass=s.mass[i],e=s.internalEnergy[i];
            if(width<=0 || mass<=0 || e<=0) throw std::domain_error("invalid Lagrangian cell");
            double density=mass/width;
            p[i]=(physics_.gamma()-1)*density*e;
            double sound=std::sqrt(physics_.gamma()*p[i]/density);
            double compression=std::max(0.0,s.velocity[i]-s.velocity[i+1]);
            // CHECK: ART_VISC
            q[i]=density*compression*(linear_*sound+quadratic_*compression);
        }
        std::fill(a.begin(),a.end(),0.0);
        for(int i=1;i<n;++i) a[i]=(p[i-1]+q[i-1]-p[i]-q[i])/(0.5*(s.mass[i-1]+s.mass[i]));
        if(periodic_) {
            a[0]=(p[n-1]+q[n-1]-p[0]-q[0])/(0.5*(s.mass[0]+s.mass[n-1]));
            a[n]=a[0];
        }
    };
    spatial(pressure,viscosity,acc);
    if (energyForm_!="legacy") {
        // §13.3 and §13.7: velocities at half levels; §13.8 uses alpha1=alpha4=0,
        // alpha2=alpha3=alpha5=1/2 for the fully conservative weighted scheme.
        const bool weighted=energyForm_=="weighted", divergence=energyForm_=="divergence";
        std::vector<double> old(n+1),positions(n+1),nodeFlux(n+1);
        for (int i=0;i<=n;++i) {
            old[i]=s.velocity[i];
            const double interval=weighted ? dt : (step.previousDt+dt)/2;
            s.velocity[i]+=interval*acc[i];
            const double velocity=weighted ? 0.5*(old[i]+s.velocity[i]) : s.velocity[i];
            positions[i]=mesh.face(i)+dt*velocity;
            if (divergence) {
                const int l=i==0 ? (periodic_ ? n-1 : 0) : i-1;
                const int r=i==n ? (periodic_ ? 0 : n-1) : i;
                nodeFlux[i]=0.5*(pressure[l]+viscosity[l]+pressure[r]+viscosity[r])*velocity;
            }
        }
        // CHECK: CROSS_ENERGY
        for (int i=0;i<n;++i) {
            const double width=positions[i+1]-positions[i],delta=width-mesh.dx(i);
            if (width<=0) throw std::domain_error("Lagrangian mesh tangling");
            const double p=pressure[i],q=viscosity[i],e=s.internalEnergy[i];
            if (weighted)
                s.internalEnergy[i]=e-(p+q)*delta/s.mass[i];
            else if (divergence) {
                const double kOld=0.25*(old[i]*old[i]+old[i+1]*old[i+1]);
                const double kNew=0.25*(s.velocity[i]*s.velocity[i]+s.velocity[i+1]*s.velocity[i+1]);
                s.internalEnergy[i]=e+kOld-kNew-dt*(nodeFlux[i+1]-nodeFlux[i])/s.mass[i];
            } else {
                const double v=0.5*(physics_.gamma()-1)*delta;
                s.internalEnergy[i]=(e*(1-v/mesh.dx(i))-q*delta/s.mass[i])/(1+v/width);
            }
            if (!std::isfinite(s.internalEnergy[i]) || s.internalEnergy[i]<=0)
                throw std::domain_error("invalid internal energy");
        }
        for(int i=0;i<=n;++i) if(positions[i]<mesh.face(i)) mesh.move(i,positions[i]);
        for(int i=n;i>=0;--i) if(positions[i]>mesh.face(i)) mesh.move(i,positions[i]);
        return;
    }
    std::vector<double> oldWidths(n),newPositions(n+1),oldEnergy(n),oldVelocity(n+1);
    for(int i=0;i<n;++i){oldWidths[i]=mesh.dx(i);oldEnergy[i]=s.internalEnergy[i];}
    for(int i=0;i<=n;++i){
        oldVelocity[i]=s.velocity[i];
        s.velocity[i]+=0.5*dt*acc[i];
        if(fixedEnds_ && (i==0 || i==n)) s.velocity[i]=0;
        newPositions[i]=mesh.face(i)+dt*s.velocity[i];
    }
    for(int i=0;i<n;++i) {
        double width=newPositions[i+1]-newPositions[i];
        if(width<=0) throw std::domain_error("Lagrangian mesh tangling");
        double delta=width-oldWidths[i];
        double coefficient=0.5*(physics_.gamma()-1)*delta;
        double numerator=oldEnergy[i]*(1-coefficient/oldWidths[i])-viscosity[i]*delta/s.mass[i];
        double denominator=1+coefficient/width;
        if(denominator<=0) throw std::domain_error("invalid energy update");
        s.internalEnergy[i]=numerator/denominator;
        if(s.internalEnergy[i]<=0 || !std::isfinite(s.internalEnergy[i])) throw std::domain_error("invalid internal energy");
    }
    for(int i=0;i<=n;++i) if(newPositions[i]<mesh.face(i)) mesh.move(i,newPositions[i]);
    for(int i=n;i>=0;--i) if(newPositions[i]>mesh.face(i)) mesh.move(i,newPositions[i]);
    std::vector<double> nextP(n),nextQ(n),nextA(n+1);
    spatial(nextP,nextQ,nextA);
    for(int i=0;i<=n;++i) {
        s.velocity[i]+=0.5*dt*nextA[i];
        if(fixedEnds_ && (i==0 || i==n)) s.velocity[i]=0;
    }
}
}
