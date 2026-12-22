#include <CFDToolkit.hpp>
#include <IO.hpp>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <filesystem>

namespace {
void usage() {
    std::cout << "CFDToolkit: one-dimensional Euler solver\n"
        << "  cfdtoolkit cases\n        cfdtoolkit run --input inputs/sod.ini\n"
        << "  cfdtoolkit run --task examples/task\n"
        << "  cfdtoolkit resume --run RESULTS_DIR --step N --task TASK_DIR\n"
        << "  cfdtoolkit validate --config examples/sod.json\n"
        << "  cfdtoolkit run --config examples/sod.json [--output DIR]\n"
        << "  cfdtoolkit run --case toro1 --scheme gkr --cells 200 --cfl 0.45 --output DIR\n"
        << "  cfdtoolkit run --case toro1 --scheme vnr --cells 200 --cfl 0.3 --output DIR\n"
        << "Options: --case --config --scheme --solver --boundary --cells"
        << " --cfl --start --end --min-dt --max-dt --output --threads --visc-linear --visc-quadratic\n";
}
std::map<std::string, std::string> arguments(int count, char** values) {
    std::map<std::string, std::string> result;
    for (int index = 2; index < count; index += 2) {
        if (index + 1 >= count || values[index][0] != '-' || values[index][1] != '-')
            throw std::invalid_argument("expected --option value");
        const std::string key = values[index] + 2;
        if (result.count(key)) throw std::invalid_argument("duplicate option: " + key);
        result[key] = values[index + 1];
    }
    return result;
}
std::string value(const std::map<std::string, std::string>& args,
    const std::string& key, const std::string& fallback) {
    const auto found = args.find(key);
    return found == args.end() ? fallback : found->second;
}
void overrideNumber(double& target, const std::map<std::string, std::string>& args,
    const std::string& key) {
    if (!args.count(key)) return;
    std::size_t consumed = 0;
    const double result = std::stod(args.at(key), &consumed);
    if (!std::isfinite(result) || consumed != args.at(key).size())
        throw std::invalid_argument("invalid value for " + key);
    target = result;
}
void overrideInt(int& target, const std::map<std::string, std::string>& args,
    const std::string& key) {
    if (!args.count(key)) return;
    std::size_t consumed = 0;
    const int result = std::stoi(args.at(key), &consumed);
    if (consumed != args.at(key).size()) throw std::invalid_argument("invalid value for " + key);
    target = result;
}
cfd::RunConfig configuration(const std::map<std::string, std::string>& args) {
    static const std::map<std::string, int> allowed{
        {"input",1},{"task",1},{"run",1},{"step",1},{"case",1},{"config",1},{"scheme",1},{"solver",1},
        {"boundary",1},{"cells",1},{"cfl",1},{"start",1},{"end",1},{"min-dt",1},{"max-dt",1},{"output",1},{"threads",1},
        {"visc-linear",1},{"visc-quadratic",1}};
    for (const auto& entry : args) {
        if (!allowed.count(entry.first)) throw std::invalid_argument("unknown option: " + entry.first);
    }
    if (args.count("input")) {
        if (args.size() != 1) throw std::invalid_argument("--input defines the entire calculation");
        return cfd::IO().loadExam(args.at("input"));
    }
    if (args.count("task") && (args.count("case") || args.count("config")))
        throw std::invalid_argument("--task cannot be combined with --case or --config");
    if (args.count("case") && args.count("config"))
        throw std::invalid_argument("use --case or --config, not both");
    cfd::RunConfig config = args.count("task") ? cfd::IO().loadTask(args.at("task"))
        : args.count("config") ? cfd::IO().load(args.at("config"))
        : cfd::IO::preset(value(args, "case", "toro1"));
    config.scheme = value(args, "scheme", config.scheme);
    config.solver = value(args, "solver", config.solver);
    config.boundary = value(args, "boundary", config.boundary);
    config.output = value(args, "output", config.output);
    overrideNumber(config.cfl, args, "cfl");
    overrideNumber(config.viscosityLinear, args, "visc-linear");
    overrideNumber(config.viscosityQuadratic, args, "visc-quadratic");
    overrideNumber(config.startTime, args, "start");
    overrideNumber(config.endTime, args, "end");
    overrideNumber(config.minDt, args, "min-dt");
    overrideNumber(config.maxDt, args, "max-dt");
    overrideInt(config.threads, args, "threads");
    if (args.count("cells")) {
        const std::string raw = args.at("cells");
        std::size_t consumed = 0;
        const unsigned long long count = std::stoull(raw, &consumed);
        if (consumed != raw.size() || count < 4 || count > 100000000)
            throw std::invalid_argument("cells must be an integer in [4, 100000000]");
        config.cells = static_cast<std::size_t>(count);
    }
    if (args.count("end")) config.outputTimes.clear();
    if(args.count("run")) config.resumeDirectory=args.at("run");
    if(args.count("step")) {
        if(!args.count("run"))throw std::invalid_argument("--step requires --run");
        std::size_t used=0;
        config.resumeStep=std::stoull(args.at("step"),&used);
        if(used!=args.at("step").size())throw std::invalid_argument("invalid step");
    }
    return config;
}
}
int main(int argc, char** argv) {
    try {
        if (argc < 2 || std::string(argv[1]) == "--help") { usage(); return 0; }
        const std::string command = argv[1];
        if (command == "cases") {
            std::cout << "toro1 toro2 toro3 toro4 toro5 smooth lax riemann uniform\n";
            return 0;
        }
        if (command != "run" && command != "validate" && command != "resume") {
            usage();
            return 2;
        }
        const auto args = arguments(argc, argv);
        const cfd::RunConfig config = configuration(args);
        if(command=="resume" && (config.resumeDirectory.empty() || !args.count("step")))
            throw std::invalid_argument("resume requires --run DIR --step N");
        if(command=="run" && !config.resumeDirectory.empty())
            throw std::invalid_argument("use resume command to continue a run");
        if (command == "validate") {
            cfd::CFDToolkit check(config);
            std::cout << "configuration valid\n";
            return 0;
        }
        cfd::CFDToolkit simulation(config);
        const cfd::ResultMetrics metrics = simulation.run();
        std::cout << "OK output=" << metrics.outputDirectory << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << '\n';
        return 1;
    }
}
