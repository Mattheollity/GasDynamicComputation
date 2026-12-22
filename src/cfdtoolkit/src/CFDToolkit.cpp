#include "CFDToolkit.hpp"
#include "ScalarRun.hpp"
#include "ScalarScheme.hpp"
#include "RegularMesh.hpp"
#include "OutflowBoundary.hpp"
#include "PeriodicBoundary.hpp"
#include "ReflectBoundary.hpp"
#include "GodunovScheme.hpp"
#include "GodunovKolganScheme.hpp"
#include "GodunovKolganRodionovScheme.hpp"
#include "CrossScheme.hpp"
#include "ENOScheme.hpp"
#include "WENOScheme.hpp"
#include "LimitedReconstructionScheme.hpp"
#include "MacCormackScheme.hpp"
#include "SimulationInitializer.hpp"
#include "SimulationOutput.hpp"
#include "Reference.hpp"
#include "ExactRiemann.hpp"
#include "HLLRiemann.hpp"
#include "HLLCRiemann.hpp"
#include "RoeRiemann.hpp"
#include "OsherRiemann.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <memory>
#include <sstream>
#include <filesystem>
#include <fstream>
#include <ctime>
#include <cstdlib>
#include <stdexcept>
namespace cfd {
namespace {
class MixedBoundary final : public Boundary {
public:
    MixedBoundary(bool leftReflect, bool rightReflect)
        : leftReflect_(leftReflect), rightReflect_(rightReflect) {}
    void apply(SimulationState& state, const Mesh& mesh) const override {
        const int n = mesh.cells();
        for (int j = 1; j <= mesh.ghost(); ++j) {
            const int l = leftReflect_ ? j-1 : 0;
            const int r = rightReflect_ ? n-j : n-1;
            state.density[-j] = state.density[l];
            state.energy[-j] = state.energy[l];
            state.momentum[-j] = (leftReflect_ ? -1 : 1)*state.momentum[l];
            state.density[n+j-1] = state.density[r];
            state.energy[n+j-1] = state.energy[r];
            state.momentum[n+j-1] = (rightReflect_ ? -1 : 1)*state.momentum[r];
        }
    }
private:
    bool leftReflect_, rightReflect_;
};
// CHECK: BOUNDARY
std::unique_ptr<Boundary> makeBoundary(const std::string& type, const std::string& right) {
    if (!right.empty() && right != type)
        return std::make_unique<MixedBoundary>(type == "reflect", right == "reflect");
    if(type=="outflow" || type=="transmissive") return std::make_unique<OutflowBoundary>();
    if(type=="periodic") return std::make_unique<PeriodicBoundary>();
    if(type=="reflect") return std::make_unique<ReflectBoundary>();
    throw std::invalid_argument("unknown boundary");
}
bool isHighOrder(const std::string& scheme) {
    return scheme == "eno3" || scheme == "weno5" || scheme == "eno" || scheme == "weno";
}
bool isCross(const std::string& scheme) {
    return scheme == "vnr" || scheme.rfind("cross_q", 0) == 0;
}
// CHECK: RIEMANN_FACTORY
const Riemann& makeRiemann(const RunConfig& config, const ExactRiemann& exact, const HLLRiemann& hll, const HLLCRiemann& hllc, const RoeRiemann& roe, const OsherRiemann& osher) {
    if (config.solver == "exact" || (config.solver == "none" && (isCross(config.scheme) || config.scheme.rfind("maccormack",0)==0))) return exact;
    if (config.solver == "hll") return hll;
    if (config.solver == "hllc") return hllc;
    if (config.solver == "roe" || config.solver == "roe_nofix" || config.solver == "roe_raw") return roe;
    if (config.solver == "osher") return osher;
    throw std::invalid_argument("unsupported Riemann solver");
}
std::string timestamp() {
    const auto now=std::chrono::system_clock::now();
    const std::time_t t=std::chrono::system_clock::to_time_t(now);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm,&t);
#else
    localtime_r(&t,&tm);
#endif
    std::ostringstream s;s<<std::put_time(&tm,"%Y-%m-%d_%H-%M-%S");return s.str();
}
std::string shellQuote(const std::string& value) {
    std::string result="'";
    for(char c:value) {if(c=='\'')result+="'\\''";else result+=c;}
    return result+"'";
}
void archiveParameters(const std::string& output, const std::string& taskDir, const std::string& name) {
    namespace fs=std::filesystem;
    const fs::path staging=fs::path(output)/(".archive_"+name);
    fs::create_directories(staging);
    if(!taskDir.empty()) {
        for(const auto& entry:fs::directory_iterator(taskDir)) {
            if(entry.is_regular_file() && entry.path().extension()==".cfg")
                fs::copy_file(entry.path(),staging/entry.path().filename(),fs::copy_options::overwrite_existing);
        }
    }
    const std::string sourceName=name.rfind("parameters_resume_step_",0)==0
        ? "effective_config_resume_step_"+name.substr(std::string("parameters_resume_step_").size())+".json"
        : "effective_config.json";
    fs::copy_file(fs::path(output)/sourceName,staging/"effective_config.json",fs::copy_options::overwrite_existing);
    // Archive contains the exact parameter files and the effective normalized configuration.
    const std::string command="cd "+shellQuote(staging.string())+" && zip -q -X "+
        shellQuote((fs::absolute(output)/(name+".zip")).string())+" ./*";
    if(std::system(command.c_str())!=0)throw std::runtime_error("cannot create parameter archive (zip required)");
    fs::remove_all(staging);
}
void saveCheckpoint(const std::string& dir, const Mesh& mesh,const SimulationState& s,
                    bool cross,std::size_t step,const std::string& scheme) {
    namespace fs=std::filesystem;
    fs::create_directories(fs::path(dir)/"checkpoints");
    std::ofstream out(fs::path(dir)/"checkpoints"/("step_"+std::to_string(step)+".dat"));
    if(!out)throw std::runtime_error("cannot write checkpoint");
    out<<std::setprecision(17)<<"CFDToolkit_checkpoint_v1 "<<scheme<<' '<<mesh.cells()<<' '<<cross<<' '<<step<<' '<<s.time<<'\n';
    if(cross) {
        for(int i=0;i<=mesh.cells();++i)out<<mesh.face(i)<<' '<<s.velocity[i]<<'\n';
        for(int i=0;i<mesh.cells();++i)out<<s.mass[i]<<' '<<s.internalEnergy[i]<<'\n';
    } else {
        for(int i=0;i<mesh.cells();++i)out<<s.density[i]<<' '<<s.momentum[i]<<' '<<s.energy[i]<<'\n';
    }
    if(!out)throw std::runtime_error("checkpoint write failed");
}
void restoreCheckpoint(const std::string& dir, Mesh& mesh,SimulationState& s,
                       bool cross,std::size_t step,const std::string& scheme) {
    namespace fs=std::filesystem;
    std::ifstream in(fs::path(dir)/"checkpoints"/("step_"+std::to_string(step)+".dat"));
    if(!in)throw std::runtime_error("checkpoint not found for step "+std::to_string(step));
    std::string magic,method;int cells=0;bool lag=false;std::size_t savedStep=0;
    in>>magic>>method>>cells>>lag>>savedStep>>s.time;
    if(magic!="CFDToolkit_checkpoint_v1"||method!=scheme||cells!=mesh.cells()||lag!=cross||savedStep!=step)
        throw std::runtime_error("checkpoint incompatible with requested calculation");
    if(cross) {
        for(int i=0;i<=mesh.cells();++i) {double x=0;in>>x>>s.velocity[i];mesh.move(i,x);}
        for(int i=0;i<mesh.cells();++i)in>>s.mass[i]>>s.internalEnergy[i];
    } else for(int i=0;i<mesh.cells();++i)in>>s.density[i]>>s.momentum[i]>>s.energy[i];
    if(!in)throw std::runtime_error("truncated checkpoint");
}
std::string timeName(double time) {
    std::ostringstream stream;
    stream<<std::fixed<<std::setprecision(8)<<time;
    return stream.str();
}
}
class CFDToolkit::Implementation {
public:
    explicit Implementation(RunConfig config) : config_(std::move(config)), physics_(config_.gamma),
        mesh_(config_.xMin,config_.xMax,static_cast<int>(config_.cells),isHighOrder(config_.scheme) ? 3 : 2),
        initial_(!config_.examInput.empty() && config_.caseName != "smooth" ? "riemann" : config_.caseName,config_.left,config_.right,config_.split),
        exactRiemann_(physics_),hllRiemann_(physics_),hllcRiemann_(physics_),
        roeRiemann_(physics_, config_.solver!="roe_nofix", config_.solver=="roe"),osherRiemann_(physics_),
        riemann_(makeRiemann(config_, exactRiemann_, hllRiemann_, hllcRiemann_,roeRiemann_,osherRiemann_)),
        reference_(initial_,physics_,exactRiemann_),
        output_(mesh_,physics_,io_,reference_) {
        if(config_.scheme=="godunov") scheme_=std::make_unique<GodunovScheme>(physics_,riemann_);
        else if(config_.scheme=="gk") scheme_=std::make_unique<GodunovKolganScheme>(physics_,riemann_);
        else if(config_.scheme=="gkr") scheme_=std::make_unique<GodunovKolganRodionovScheme>(physics_,riemann_);
        else if(config_.scheme=="eno" || config_.scheme=="eno3") scheme_=std::make_unique<ENOScheme>(physics_,riemann_,config_.characteristic);
        else if(config_.scheme=="weno" || config_.scheme=="weno5") scheme_=std::make_unique<WENOScheme>(physics_,riemann_,config_.characteristic);
        else if((config_.scheme=="limited" || config_.scheme=="semenov")) scheme_=std::make_unique<LimitedReconstructionScheme>(physics_,riemann_);
        else if(config_.scheme.rfind("maccormack",0)==0) scheme_=std::make_unique<MacCormackScheme>(physics_,riemann_,config_.maccormackKappa,config_.maccormackAlternate);
        else if(isCross(config_.scheme)) scheme_=std::make_unique<CrossScheme>(physics_,riemann_,config_.viscosityLinear,config_.viscosityQuadratic,config_.boundary=="reflect",config_.boundary=="periodic",config_.crossEnergy);
        else throw std::invalid_argument("unknown scheme");
        boundary_=makeBoundary(config_.boundary, config_.rightBoundary);
        if (config_.profileParts) static_cast<HighOrderScheme&>(*scheme_).enableProfiling();
        config_.left=initial_.leftState();
        config_.right=initial_.rightState();
    }
    ResultMetrics run() {
        const auto start=std::chrono::steady_clock::now();
        namespace fs=std::filesystem;
        if(!config_.resumeDirectory.empty()) {
            config_.output=fs::absolute(config_.resumeDirectory).string();
        } else if(!config_.taskDirectory.empty()) {
            const fs::path base=config_.output;
            fs::create_directories(base);
            fs::path candidate=base/timestamp();
            for(int suffix=1;fs::exists(candidate);++suffix)
                candidate=base/(timestamp()+"_"+std::to_string(suffix));
            config_.output=candidate.string();
        }
        fs::create_directories(config_.output);
        const bool cross=isCross(config_.scheme);
        SimulationState state= cross ? initializer_.createLagrangian(initial_,mesh_,physics_)
                                     : initializer_.create(initial_,mesh_,physics_);
        if(cross) {
            if(config_.boundary=="reflect") {state.velocity[0]=0;state.velocity[mesh_.cells()]=0;}
            if(config_.boundary=="periodic") {
                double mean=0.5*(state.velocity[0]+state.velocity[mesh_.cells()]);
                state.velocity[0]=mean;state.velocity[mesh_.cells()]=mean;
            }
            std::vector<double> nodes;
            nodes.reserve(static_cast<std::size_t>(mesh_.cells()+2*mesh_.ghost()+1));
            for(int i=-mesh_.ghost();i<=mesh_.cells()+mesh_.ghost();++i) nodes.push_back(mesh_.face(i));
            moving_=std::make_unique<Mesh>(std::move(nodes),mesh_.ghost());
        }
        Mesh& grid=cross ? *moving_ : static_cast<Mesh&>(mesh_);
        std::size_t stepOffset=0;
        if(!config_.resumeDirectory.empty()) {
            restoreCheckpoint(config_.output,grid,state,cross,config_.resumeStep,config_.scheme);
            if(config_.endTime<=state.time)throw std::invalid_argument("end_time must exceed checkpoint time");
            config_.startTime=state.time;
            stepOffset=config_.resumeStep;
            config_.outputTimes.erase(std::remove_if(config_.outputTimes.begin(),config_.outputTimes.end(),
                [&](double t){return t<state.time;}),config_.outputTimes.end());
        }
        const std::string rootDirectory=config_.output;
        const bool resuming=!config_.resumeDirectory.empty();
        const std::string configName=resuming
            ? "effective_config_resume_step_"+std::to_string(config_.resumeStep)+".json"
            : "effective_config.json";
        io_.effectiveConfiguration(rootDirectory+"/"+configName,config_);
        if(resuming) {
            namespace fs=std::filesystem;
            // Keep the initial run immutable; put resumed profiles and checkpoints in a branch.
            const fs::path branch=fs::path(rootDirectory)/"continuations"/
                ("step_"+std::to_string(config_.resumeStep)+"_"+timestamp());
            if(fs::exists(branch))throw std::runtime_error("continuation directory already exists");
            fs::create_directories(branch);
            config_.output=branch.string();
            fs::copy_file(fs::path(rootDirectory)/configName,branch/"effective_config.json");
        }
        if (!config_.examInput.empty()) {
            const auto destination = fs::absolute(fs::path(config_.output)/"input.ini");
            if (fs::path(config_.examInput).lexically_normal() != destination.lexically_normal())
                fs::copy_file(config_.examInput, destination, fs::copy_options::overwrite_existing);
            fs::remove(fs::path(config_.output)/"run_info.txt");
        } else archiveParameters(rootDirectory,config_.taskDirectory,
            config_.resumeDirectory.empty()?"parameters_initial":("parameters_resume_step_"+std::to_string(config_.resumeStep)));
        struct Writer final : Output {
            SimulationOutput& output;
            IO& io;
            const std::string& directory;
            bool cross;
            std::string scheme;
            std::size_t offset;
            std::size_t every;
            std::size_t writes=0;
            double ioSeconds=0;
            double finalTime;
            bool exam;
            Writer(SimulationOutput& o, IO& i, const std::string& d, bool c,
                   std::string method,std::size_t start,std::size_t interval,double end,bool examMode)
                :output(o),io(i),directory(d),cross(c),scheme(std::move(method)),offset(start),every(interval),finalTime(end),exam(examMode){}
            void checkpoint(const Mesh& mesh,const SimulationState& state,std::size_t step) override {
                const std::size_t absolute=offset+step;
                if(every && absolute%every==0) {
                    const auto begin=std::chrono::steady_clock::now();
                    saveCheckpoint(directory,mesh,state,cross,absolute,scheme);
                    ioSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
                }
            }
            void write(const Mesh& mesh,const SimulationState& state) override {
                const auto begin=std::chrono::steady_clock::now();
                const std::string suffix=exam && state.time==finalTime ? "final.csv" : "t_"+timeName(state.time)+".csv";
                if(cross) {
                    output.saveLagrangian(directory+"/profile_"+suffix,mesh,state);
                    output.saveLagrangianNodes(directory+"/nodes_"+suffix,mesh,state);
                } else output.save(directory+"/profile_"+suffix,state);
                ++writes;
                ioSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
            }
        } writer(output_,io_,config_.output,cross,config_.scheme,stepOffset,config_.checkpointEvery,config_.endTime,!config_.examInput.empty());
        if(config_.checkpointEvery) saveCheckpoint(config_.output,grid,state,cross,stepOffset,config_.scheme);
        SolveParameters parameters;
        parameters.startTime=config_.startTime;
        parameters.endTime=config_.endTime;
        parameters.cfl=config_.cfl;
        parameters.startupCfl=config_.startupCfl;
        parameters.startupSteps=config_.startupSteps;
        if (config_.spatial5TimeStep) {
            const double scale = std::pow(grid.dx(),2.0/3);
            parameters.cfl *= scale;
            parameters.startupCfl *= scale;
        }
        parameters.retryRejectedSteps=config_.examInput.empty();
        parameters.stepOffset=stepOffset;
        parameters.minDt=config_.minDt;
        parameters.maxDt=config_.maxDt;
        parameters.threads=config_.threads;
        parameters.parallelMode=config_.threads>1 ? ParallelMode::OpenMP : ParallelMode::Serial;
        parameters.outputTimes=config_.outputTimes;
        parameters.output=&writer;
        class BoundedScheme final : public Scheme {
        public:
            BoundedScheme(const Physics& p,const Riemann& r,const Scheme& inner,const Boundary& boundary,bool highOrder)
                :Scheme(p,r),inner_(inner),boundary_(boundary),highOrder_(highOrder){}
            void evaluate(Step& step) const override {
                step.boundary=&boundary_;
                if (!highOrder_) boundary_.apply(step.state,step.mesh);
                inner_.evaluate(step);
                if (highOrder_) return;
                for(int i=0;i<step.mesh.cells();++i)
                    physics_.primitive({step.state.density[i],step.state.momentum[i],step.state.energy[i]});
            }
        private:
            const Scheme& inner_;
            const Boundary& boundary_;
            bool highOrder_;
        } bounded(physics_,riemann_,*scheme_,*boundary_,isHighOrder(config_.scheme));
        const auto computeStart=std::chrono::steady_clock::now();
        ComputationTask task{grid, state, parameters};
        const std::size_t steps = cross ? scheme_->solve(task)
                                        : bounded.solve(task);
        const double computeSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-computeStart).count()-writer.ioSeconds;
        if (!config_.examInput.empty()) {
            if (isHighOrder(config_.scheme))
                static_cast<const HighOrderScheme&>(*scheme_).writeDiagnostics(state,grid,*boundary_,
                    config_.output+"/reconstruction.csv");
            ResultMetrics result;
            result.steps=steps;
            result.time=state.time;
            result.computeSeconds=computeSeconds;
            result.outputDirectory=config_.output;
            result.wallSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            // CHECK: RUN_META
            std::ofstream info(fs::path(config_.output)/"run_info.txt");
            info << std::setprecision(17) << "cpu_s=" << computeSeconds << '\n'
                 << "steps=" << steps << '\n'
                 << "commit=" << CFD_GIT_COMMIT << '\n'
                 << "compiler=" << CFD_COMPILER << '\n'
                 << "flags=" << CFD_BUILD_FLAGS << '\n'
                 << "date=" << timestamp() << '\n';
            if (config_.solver=="roe" || config_.solver=="roe_raw" || config_.solver=="roe_nofix")
                info << "roe_hll_fallbacks=" << roeRiemann_.fallbackCount() << '\n';
            if (config_.scheme=="semenov")
                info << "passes=" << static_cast<const LimitedReconstructionScheme&>(*scheme_).passes() << '\n';
            if (config_.profileParts) {
                const auto parts=static_cast<const HighOrderScheme&>(*scheme_).timings();
                info << "profile_parts=true\n"
                     << "characteristics_s=" << parts.characteristics << '\n'
                     << "reconstruction_s=" << parts.reconstruction << '\n'
                     << "flux_s=" << parts.flux << '\n';
            }
            if (!info) throw std::runtime_error("cannot write run metadata");
            return result;
        }
        if(cross) {
            output_.saveLagrangian(config_.output+"/profile_final.csv",grid,state);
            output_.saveLagrangianNodes(config_.output+"/nodes_final.csv",grid,state);
        } else output_.save(config_.output+"/profile_final.csv",state);
        ResultMetrics result=cross ? output_.metricsLagrangian(grid,state) : output_.metrics(state);
        result.steps=steps;
        result.outputDirectory=config_.output;
        result.computeSeconds=computeSeconds;
        result.wallSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        // Metrics are intentionally not persisted: postprocessing is external.
        return result;
    }
private:
    RunConfig config_;
    Physics physics_;
    RegularMesh mesh_;
    Initial initial_;
    ExactRiemann exactRiemann_;
    HLLRiemann hllRiemann_;
    HLLCRiemann hllcRiemann_;
    RoeRiemann roeRiemann_;
    OsherRiemann osherRiemann_;
    const Riemann& riemann_;
    IO io_;
    Reference reference_;
    SimulationOutput output_;
    SimulationInitializer initializer_;
    std::unique_ptr<Scheme> scheme_;
    std::unique_ptr<Boundary> boundary_;
    std::unique_ptr<Mesh> moving_;
};
CFDToolkit::CFDToolkit(RunConfig config) {
    if (scalarTest(config.caseName)) scalarConfig_=std::move(config);
    else implementation_=std::make_unique<Implementation>(std::move(config));
}
CFDToolkit::~CFDToolkit()=default;
ResultMetrics CFDToolkit::run(){return scalarConfig_ ? runScalar(*scalarConfig_) : implementation_->run();}
}
