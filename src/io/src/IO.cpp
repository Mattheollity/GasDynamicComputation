#include <IO.hpp>
#include <Filesystem.hpp>
#include "JsonParser.hpp"
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace cfd {
namespace {
using J = JsonParser;
void applyState(Primitive& gas, const JsonValue& root, const std::string& prefix) {
    gas.density = J::number(J::find(root, prefix + ".rho"), gas.density);
    gas.velocity = J::number(J::find(root, prefix + ".u"), gas.velocity);
    gas.pressure = J::number(J::find(root, prefix + ".p"), gas.pressure);
}
std::vector<double> readTimes(const JsonValue& root) {
    const JsonValue* times = J::find(root, "output.times");
    if (!times) return {};
    if (!times->isArray) throw std::invalid_argument("output.times must be an array");
    std::vector<double> result;
    for (const JsonValue& value : times->array) result.push_back(J::number(&value, 0.0));
    return result;
}
}
RunConfig IO::preset(const std::string& name) {
    RunConfig config;
    config.caseName = name;
    if (name == "toro2") config.endTime = 0.15;
    if (name == "toro3") config.endTime = 0.012;
    if (name == "toro4" || name == "toro5") config.endTime = 0.035;
    if (name == "lax") config.endTime = 0.16;
    if (name == "smooth") { config.endTime = 1.0; config.boundary = "periodic"; }
    return config;
}
RunConfig IO::load(const std::string& path) const {
    const JsonValue root = JsonParser(Filesystem().read(path)).parse();
    if (!root.isObject) throw std::invalid_argument("configuration must be a JSON object");
    const std::string name = J::string(J::find(root, "initial_condition.type"), "toro1");
    RunConfig config = preset(name);
    const double dimension = J::number(J::find(root, "simulation.dimension"), 1.0);
    if (dimension != 1.0) throw std::invalid_argument("only one-dimensional grids are implemented");
    const std::string equation = J::string(J::find(root, "physics.eos"), "ideal_gas");
    if (equation != "ideal_gas") throw std::invalid_argument("only ideal_gas EOS is implemented");
    config.gamma = J::number(J::find(root, "physics.gamma"), config.gamma);
    config.cfl = J::number(J::find(root, "simulation.cfl"), config.cfl);
    config.startTime = J::number(J::find(root, "simulation.t_start"), config.startTime);
    config.endTime = J::number(J::find(root, "simulation.t_end"), config.endTime);
    config.minDt = J::number(J::find(root, "simulation.dt_min"), config.minDt);
    config.maxDt = J::number(J::find(root, "simulation.dt_max"), config.maxDt);
    config.xMin = J::number(J::find(root, "grid.x_min"), config.xMin);
    config.xMax = J::number(J::find(root, "grid.x_max"), config.xMax);
    const double cells = J::number(J::find(root, "grid.cells"), static_cast<double>(config.cells));
    if (cells < 4.0 || cells > 100000000 || std::floor(cells) != cells) throw std::invalid_argument("invalid cells");
    config.cells = static_cast<std::size_t>(cells);
    config.scheme = J::string(J::find(root, "scheme.type"), config.scheme);
    config.viscosityLinear = J::number(J::find(root, "scheme.viscosity_linear"), config.viscosityLinear);
    config.viscosityQuadratic = J::number(J::find(root, "scheme.viscosity_quadratic"), config.viscosityQuadratic);
    config.solver = J::string(J::find(root, "riemann_solver.type"), config.solver);
    config.boundary = J::string(J::find(root, "boundary_conditions.type"), config.boundary);
    const std::string leftBoundary = J::string(J::find(root, "boundary_conditions.left"), "");
    const std::string rightBoundary = J::string(J::find(root, "boundary_conditions.right"), "");
    if (!leftBoundary.empty() && leftBoundary != rightBoundary)
        throw std::invalid_argument("different left and right boundaries are not supported");
    if (!leftBoundary.empty()) config.boundary = leftBoundary == "transmissive" ? "outflow" : leftBoundary;
    config.output = J::string(J::find(root, "output.directory"), config.output);
    config.split = J::number(J::find(root, "initial_condition.x0"), config.split);
    applyState(config.left, root, "initial_condition.left");
    applyState(config.right, root, "initial_condition.right");
    const double ghost = J::number(J::find(root, "grid.ghost_cells"), 2.0);
    if (ghost != 2.0) throw std::invalid_argument("two ghost cells per side are required");
    config.outputTimes = readTimes(root);
    return config;
}
std::string IO::formatNumber(double value) {
    std::ostringstream output;
    output << std::setprecision(16) << value;
    return output.str();
}
void IO::effectiveConfiguration(const std::string& path, const RunConfig& config) const {
    std::ostringstream out;
    out << std::setprecision(16);
    out << "{\n  \"case\": \"" << config.caseName << "\",\n";
    out << "  \"scheme\": \"" << config.scheme << "\",\n";
    out << "  \"solver\": \"" << config.solver << "\",\n";
    out << "  \"boundary\": \"" << config.boundary << "\",\n";
    out << "  \"boundary_right\": \"" << (config.rightBoundary.empty() ? config.boundary : config.rightBoundary) << "\",\n";
    out << "  \"variables\": \"" << (config.characteristic ? "characteristic" : "conservative") << "\",\n";
    out << "  \"kappa\": " << config.maccormackKappa << ",\n";
    out << "  \"alternate\": " << (config.maccormackAlternate ? "true" : "false") << ",\n";
    out << "  \"dt_mode\": \"" << (config.spatial5TimeStep ? "spatial5" : "cfl") << "\",\n";
    out << "  \"gamma\": " << config.gamma << ",\n";
    out << "  \"cfl\": " << config.cfl << ",\n";
    out << "  \"startup_cfl\": " << config.startupCfl << ",\n";
    out << "  \"startup_steps\": " << config.startupSteps << ",\n";
    out << "  \"energy_form\": \""<<config.crossEnergy<<"\",\n";
    out << "  \"viscosity_linear\": " << config.viscosityLinear << ",\n";
    out << "  \"viscosity_quadratic\": " << config.viscosityQuadratic << ",\n";
    out << "  \"cells\": " << config.cells << ",\n";
    out << "  \"x_min\": " << config.xMin << ",\n";
    out << "  \"x_max\": " << config.xMax << ",\n";
    out << "  \"split\": " << config.split << ",\n";
    out << "  \"start_time\": " << config.startTime << ",\n";
    out << "  \"end_time\": " << config.endTime << ",\n";
    out << "  \"min_dt\": " << config.minDt << ",\n";
    out << "  \"max_dt\": " << config.maxDt << ",\n";
    out << "  \"threads\": " << config.threads << ",\n";
    out << "  \"output\": \"" << config.output << "\",\n";
    out << "  \"left\": [" << config.left.density << ", " << config.left.velocity
        << ", " << config.left.pressure << "],\n";
    out << "  \"right\": [" << config.right.density << ", " << config.right.velocity
        << ", " << config.right.pressure << "],\n";
    out << "  \"output_times\": [";
    for (std::size_t index = 0; index < config.outputTimes.size(); ++index) {
        if (index) out << ", ";
        out << config.outputTimes[index];
    }
    out << "]\n}\n";
    Filesystem().write(path, out.str());
}
void IO::profile(const std::string& path, const std::vector<ResultRow>& rows,
    const Physics& physics) const {
    std::ostringstream data;
    data << std::setprecision(16)
         << "x,rho,u,p,e,a,s,rho_exact,u_exact,p_exact,rho_exact_average\n";
    for (const ResultRow& row : rows) {
        data << row.x << ',' << row.computed.density << ',' << row.computed.velocity
             << ',' << row.computed.pressure << ',' << physics.internalEnergy(row.computed)
             << ',' << physics.soundSpeed(row.computed) << ',' << physics.entropy(row.computed)
             << ',' << row.exact.density << ',' << row.exact.velocity << ',' << row.exact.pressure
             << ',' << row.exactMeanDensity << '\n';
    }
    Filesystem().write(path, data.str());
}
void IO::metrics(const std::string& path, const RunConfig& config,
    const ResultMetrics& metrics) const {
    std::ostringstream output;
    output << "{\n"
        << "  \"case\": \"" << config.caseName << "\",\n"
        << "  \"scheme\": \"" << config.scheme << "\",\n"
        << "  \"solver\": \"" << config.solver << "\",\n"
        << "  \"boundary\": \"" << config.boundary << "\",\n"
        << "  \"cells\": " << config.cells << ",\n"
        << "  \"cfl\": " << formatNumber(config.cfl) << ",\n"
        << "  \"viscosity_linear\": " << formatNumber(config.viscosityLinear) << ",\n"
        << "  \"viscosity_quadratic\": " << formatNumber(config.viscosityQuadratic) << ",\n"
        << "  \"time\": " << formatNumber(metrics.time) << ",\n"
        << "  \"steps\": " << metrics.steps << ",\n"
        << "  \"fallbacks\": " << metrics.fallbacks << ",\n"
        << "  \"l1_density\": " << formatNumber(metrics.l1Density) << ",\n"
        << "  \"tv_excess\": " << formatNumber(metrics.excessVariation) << ",\n"
        << "  \"tv_exact\": " << formatNumber(metrics.exactVariation) << ",\n"
        << "  \"mass\": " << formatNumber(metrics.mass) << ",\n"
        << "  \"momentum\": " << formatNumber(metrics.momentum) << ",\n"
        << "  \"energy\": " << formatNumber(metrics.energy) << ",\n"
        << "  \"wall_seconds\": " << formatNumber(metrics.wallSeconds) << ",\n"
        << "  \"compute_seconds\": " << formatNumber(metrics.computeSeconds) << "\n}\n";
    Filesystem().write(path, output.str());
}
}

namespace cfd {
void IO::nodes(const std::string& path,const Mesh& mesh,const SimulationState& state) const {
    std::ostringstream data;
    data << std::setprecision(16) << "index,x,u,time\n";
    for(int i=0;i<=mesh.cells();++i) data<<i<<","<<mesh.face(i)<<","<<state.velocity[i]<<","<<state.time<<"\n";
    Filesystem().write(path,data.str());
}

}
