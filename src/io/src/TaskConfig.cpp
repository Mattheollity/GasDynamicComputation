#include "IO.hpp"
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <algorithm>
#include <cctype>
#include <cmath>
namespace cfd {
namespace {
std::string trim(std::string s) {
    auto notSpace=[](unsigned char c){return !std::isspace(c);};
    s.erase(s.begin(),std::find_if(s.begin(),s.end(),notSpace));
    s.erase(std::find_if(s.rbegin(),s.rend(),notSpace).base(),s.end());
    return s;
}
}
RunConfig IO::loadTask(const std::string& directory) const {
    namespace fs=std::filesystem;
    const fs::path root(directory);
    if(!fs::is_directory(root)) throw std::invalid_argument("task directory not found: "+directory);
    const std::map<std::string,std::vector<std::string>> sections{
        {"physics.cfg",{"gamma","solver"}},
        {"mesh.cfg",{"x_min","x_max","cells","ghost_cells"}},
        {"initial.cfg",{"case","split","left_density","left_velocity","left_pressure","right_density","right_velocity","right_pressure"}},
        {"scheme.cfg",{"type","boundary","viscosity_linear","viscosity_quadratic"}},
        {"calculation.cfg",{"start_time","end_time","min_dt","max_dt","cfl","threads","parallel_mode"}},
        {"output.cfg",{"directory","times","checkpoint_every"}}
    };
    std::map<std::string,std::string> values;
    for(const auto& section:sections) {
        std::ifstream in(root/section.first);
        if(!in) throw std::runtime_error("missing task file: "+(root/section.first).string());
        std::string line;int lineno=0;
        while(std::getline(in,line)) {
            ++lineno;
            const auto comment=line.find('#');if(comment!=std::string::npos)line.resize(comment);
            line=trim(line);if(line.empty())continue;
            const auto equal=line.find('=');
            if(equal==std::string::npos)throw std::invalid_argument(section.first+":"+std::to_string(lineno)+": expected field = value");
            const std::string key=trim(line.substr(0,equal)), val=trim(line.substr(equal+1));
            if(std::find(section.second.begin(),section.second.end(),key)==section.second.end())
                throw std::invalid_argument(section.first+": unknown field "+key);
            const std::string full=section.first+"."+key;
            if(!values.emplace(full,val).second)throw std::invalid_argument("duplicate field: "+full);
        }
    }
    auto get=[&](const std::string& section,const std::string& key,const std::string& def){
        auto it=values.find(section+".cfg."+key);return it==values.end()?def:it->second;
    };
    auto num=[&](const std::string& section,const std::string& key,double def){
        auto it=values.find(section+".cfg."+key);if(it==values.end())return def;
        std::size_t consumed=0;double result=std::stod(it->second,&consumed);
        if(consumed!=it->second.size()||!std::isfinite(result))throw std::invalid_argument("invalid number: "+it->first);
        return result;
    };
    RunConfig c=IO::preset(get("initial","case","toro1"));
    c.taskDirectory=fs::absolute(root).string();
    c.gamma=num("physics","gamma",c.gamma);c.solver=get("physics","solver",c.solver);
    c.xMin=num("mesh","x_min",c.xMin);c.xMax=num("mesh","x_max",c.xMax);
    const double cells=num("mesh","cells",static_cast<double>(c.cells));
    if(cells<4||cells>100000000||std::floor(cells)!=cells)throw std::invalid_argument("invalid cells");
    c.cells=static_cast<std::size_t>(cells);
    if(num("mesh","ghost_cells",2)!=2)throw std::invalid_argument("this version requires two ghost cells");
    c.split=num("initial","split",c.split);
    c.left={num("initial","left_density",c.left.density),num("initial","left_velocity",c.left.velocity),num("initial","left_pressure",c.left.pressure)};
    c.right={num("initial","right_density",c.right.density),num("initial","right_velocity",c.right.velocity),num("initial","right_pressure",c.right.pressure)};
    // Explicit left/right values define a custom Riemann problem, not a named preset.
    bool explicitState=false;
    for(const auto& item:values)
        if(item.first.rfind("initial.cfg.left_",0)==0 || item.first.rfind("initial.cfg.right_",0)==0)
            explicitState=true;
    if(explicitState && c.caseName!="smooth" && c.caseName!="uniform")c.caseName="riemann";
    c.scheme=get("scheme","type",c.scheme);c.boundary=get("scheme","boundary",c.boundary);
    c.viscosityLinear=num("scheme","viscosity_linear",c.viscosityLinear);
    c.viscosityQuadratic=num("scheme","viscosity_quadratic",c.viscosityQuadratic);
    c.startTime=num("calculation","start_time",c.startTime);c.endTime=num("calculation","end_time",c.endTime);
    c.minDt=num("calculation","min_dt",c.minDt);c.maxDt=num("calculation","max_dt",c.maxDt);
    c.cfl=num("calculation","cfl",c.cfl);
    const double threads=num("calculation","threads",c.threads);
    if(threads<1||threads>65536||std::floor(threads)!=threads)throw std::invalid_argument("invalid threads");
    c.threads=static_cast<int>(threads);
    const std::string parallel=get("calculation","parallel_mode",c.threads>1?"openmp":"serial");
    if(parallel!="serial"&&parallel!="openmp")throw std::invalid_argument("parallel_mode must be serial or openmp");
    if(parallel=="serial")c.threads=1;
    c.output=get("output","directory",c.output);
    const double every=num("output","checkpoint_every",1);
    if(every<1||std::floor(every)!=every)throw std::invalid_argument("checkpoint_every must be positive integer");
    c.checkpointEvery=static_cast<std::size_t>(every);
    c.outputTimes.clear();
    std::istringstream times(get("output","times",""));std::string item;
    while(std::getline(times,item,',')) {
        item=trim(item);if(item.empty())continue;
        std::size_t used=0;double value=std::stod(item,&used);
        if(used!=item.size()||!std::isfinite(value))throw std::invalid_argument("invalid output time");
        c.outputTimes.push_back(value);
    }
    return c;
}
}
