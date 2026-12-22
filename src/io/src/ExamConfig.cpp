#include "IO.hpp"
#include "ScalarScheme.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace cfd {
namespace {
std::string trim(const std::string& text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}

struct Field {
    std::string value;
    int line;
};

class Input {
public:
    explicit Input(const std::string& path) : path_(path) {
        std::ifstream file(path);
        if (!file) throw std::runtime_error("cannot open input: " + path);
        std::string line;
        while (std::getline(file, line)) {
            ++lines_;
            line = trim(line.substr(0, line.find('#')));
            if (line.empty()) continue;
            const auto eq = line.find('=');
            if (eq == std::string::npos) fail("<syntax>", lines_, "expected key = value");
            const auto key = trim(line.substr(0, eq));
            if (!fields_.emplace(key, Field{trim(line.substr(eq + 1)), lines_}).second)
                fail(key, lines_, "duplicate key");
        }
    }

    bool has(const std::string& key) const { return fields_.count(key) != 0; }

    std::string take(const std::string& key) {
        const auto it = fields_.find(key);
        if (it == fields_.end()) fail(key, lines_ + 1, "missing required key");
        const auto field = it->second;
        locations_[key] = field.line;
        fields_.erase(it);
        if (field.value.empty()) error(key, "empty value");
        return field.value;
    }

    std::string optional(const std::string& key, const std::string& fallback) {
        return has(key) ? take(key) : fallback;
    }

    double number(const std::string& key) {
        std::istringstream stream(take(key));
        double value;
        std::string extra;
        if (!(stream >> value) || !std::isfinite(value) || stream >> extra)
            error(key, "expected a finite number");
        return value;
    }

    std::size_t integer(const std::string& key, double min, double max) {
        const double value = number(key);
        if (value < min || value > max || std::floor(value) != value)
            error(key, "integer outside permitted range");
        return static_cast<std::size_t>(value);
    }

    std::vector<double> numbers(const std::string& key) {
        std::istringstream stream(take(key));
        std::vector<double> values;
        std::string token;
        while (stream >> token) {
            std::istringstream parser(token);
            double value;
            std::string extra;
            if (!(parser >> value) || !std::isfinite(value) || parser >> extra)
                error(key, "expected finite numbers");
            values.push_back(value);
        }
        if (values.empty()) error(key, "expected a list of numbers");
        return values;
    }

    void finish() const {
        if (!fields_.empty()) fail(fields_.begin()->first, fields_.begin()->second.line, "unknown key");
    }

    [[noreturn]] void error(const std::string& key, const std::string& message) const {
        const auto it = locations_.find(key);
        fail(key, it == locations_.end() ? lines_ + 1 : it->second, message);
    }

private:
    [[noreturn]] void fail(const std::string& key, int line, const std::string& message) const {
        throw std::invalid_argument(path_ + ":" + std::to_string(line) + ": " + key + ": " + message);
    }
    std::string path_;
    int lines_ = 0;
    std::map<std::string, Field> fields_;
    std::map<std::string, int> locations_;
};

Primitive state(Input& input, const std::string& key) {
    const auto v = input.numbers(key);
    if (v.size() != 3 || v[0] <= 0 || v[2] <= 0)
        input.error(key, "expected rho u p with positive rho and p");
    return {v[0], v[1], v[2]};
}

// Model problems from zachet.pdf, table on page 3 (§22.9).
// Keep the previous practice presets unchanged for the legacy interfaces.
void lectureInitial(RunConfig& c, Input& input) {
    const auto& test = c.caseName;
    if (test == "smooth") return;
    if (test == "sod") {
        c.left = {1, 0, 1}; c.right = {0.125, 0, 0.1}; c.split = 0.5;
    } else if (test == "toro1") {
        c.left = {1, 0.75, 1}; c.right = {0.125, 0, 0.1}; c.split = 0.3;
    } else if (test == "toro2") {
        c.left = {1, -2, 0.4}; c.right = {1, 2, 0.4}; c.split = 0.5;
    } else if (test == "toro3") {
        c.left = {1, 0, 1000}; c.right = {1, 0, 0.01}; c.split = 0.5;
    } else if (test == "toro4") {
        c.left = {5.99924, 19.5975, 460.894};
        c.right = {5.99242, -6.19633, 46.095}; c.split = 0.4;
    } else if (test == "toro5") {
        c.left = {1, -19.59745, 1000}; c.right = {1, -19.59745, 0.01}; c.split = 0.8;
    } else if (test == "custom") {
        c.split = input.number("x0");
        c.left = state(input, "left");
        c.right = state(input, "right");
    } else {
        input.error("test", "unknown or not yet implemented model problem");
    }
    if (c.split < c.xMin || c.split > c.xMax) input.error("x0", "outside domain");
}

std::string boundary(Input& input, const std::string& key) {
    const auto value = input.take(key);
    if (value == "transmissive") return "outflow";
    if (value == "reflective") return "reflect";
    if (value == "periodic") return value;
    input.error(key, "expected transmissive, reflective or periodic");
}
}

// CHECK: INPUT_PARSE
RunConfig IO::loadExam(const std::string& path) const {
    Input input(path);
    RunConfig c;
    c.examInput = std::filesystem::absolute(path).string();
    c.caseName = input.take("test");
    c.scheme = input.take("scheme");
    c.solver = input.take("flux");
    c.cells = input.integer("N", 4, 100000000);
    c.cfl = input.number("cfl");
    c.endTime = input.number("t_end");
    c.gamma = input.number("gamma");
    c.xMin = input.number("xmin");
    c.xMax = input.number("xmax");
    c.boundary = boundary(input, "bc_left");
    c.rightBoundary = boundary(input, "bc_right");
    c.output = input.optional("output_dir", "results/raw/run");
    c.checkpointEvery = input.has("checkpoint_every") ? input.integer("checkpoint_every", 0, 100000000) : 0;
    if (input.has("output_times")) c.outputTimes = input.numbers("output_times");

    // CHECK: INPUT_VALIDATE
    if (c.cfl <= 0 || c.cfl > 1) input.error("cfl", "must be in (0, 1]");
    if (c.endTime < 0 || (c.endTime==0 && c.caseName!="recon_sin")) input.error("t_end", "must be positive");
    if (c.gamma <= 1) input.error("gamma", "must exceed 1");
    if (c.xMax <= c.xMin) input.error("xmax", "must exceed xmin");
    if ((c.boundary == "periodic") != (c.rightBoundary == "periodic"))
        input.error("bc_right", "periodicity requires both boundaries");
    if (scalarTest(c.caseName)) {
        if (!scalarMethod(c.scheme)) input.error("scheme","not a scalar method");
        if (c.solver!="none") input.error("flux","scalar method requires none");
        if (c.boundary!="periodic" || c.rightBoundary!="periodic") input.error("bc_left","scalar models require periodic boundaries");
        if (c.xMin!=0 || c.xMax!=1) input.error("xmax","scalar models use [0,1]");
        if (c.caseName=="hopf" && c.scheme!="maccormack" && c.scheme!="maccormack_k0")
            input.error("scheme","Hopf requires MacCormack");
        if (c.scheme=="lin_third" && c.caseName!="recon_sin") input.error("scheme","lin_third is reconstruction only");
        if (c.caseName=="recon_sin" && c.endTime!=0) input.error("t_end","reconstruction only uses t_end=0");
        const auto alternating=input.optional("alternate","false");
        if (alternating!="true" && alternating!="false") input.error("alternate","expected true or false");
        c.maccormackAlternate=alternating=="true";
        c.maccormackKappa=c.scheme=="maccormack_k0" ? 0 : 1;
        if (input.has("output_format") && input.take("output_format")!="csv")
            input.error("output_format","only csv is supported");
        if (c.checkpointEvery || !c.outputTimes.empty()) input.error("checkpoint_every","scalar runs save only final profiles");
        input.finish();
        return c;
    }
    if (input.has("startup_cfl") || input.has("startup_steps")) {
        c.startupCfl = input.number("startup_cfl");
        c.startupSteps = input.integer("startup_steps", 1, 100000000);
        if (c.startupCfl <= 0 || c.startupCfl > c.cfl)
            input.error("startup_cfl", "must be in (0, cfl]");
    }
    const bool cross = c.scheme == "cross_q0" || c.scheme == "cross_q1" ||
        c.scheme == "cross_q2" || c.scheme == "cross_q12";
    const bool highOrder = c.scheme == "eno3" || c.scheme == "weno5";
    const bool mac = c.scheme == "maccormack" || c.scheme == "maccormack_k0";
    if (!cross && !highOrder && !mac && c.scheme != "godunov" && c.scheme != "gk" && c.scheme != "gkr" && c.scheme != "semenov")
        input.error("scheme", "unknown or not yet lecture-verified scheme");
    if (cross) {
        if (c.solver != "none") input.error("flux", "cross scheme requires none");
        if (c.boundary != c.rightBoundary) input.error("bc_right", "cross needs matching boundaries");
        c.crossEnergy=input.optional("energy_form","internal");
        if (c.crossEnergy!="internal" && c.crossEnergy!="divergence" && c.crossEnergy!="weighted")
            input.error("energy_form","expected internal, divergence or weighted");
        c.viscosityLinear = (c.scheme == "cross_q1" || c.scheme == "cross_q12") ? 1 : 0;
        c.viscosityQuadratic = (c.scheme == "cross_q2" || c.scheme == "cross_q12") ? 2 : 0;
        if (input.has("viscosity_linear")) c.viscosityLinear = input.number("viscosity_linear");
        if (input.has("viscosity_quadratic")) c.viscosityQuadratic = input.number("viscosity_quadratic");
        if (c.viscosityLinear < 0) input.error("viscosity_linear", "must be nonnegative");
        if (c.viscosityQuadratic < 0) input.error("viscosity_quadratic", "must be nonnegative");
    } else if (mac) {
        if (c.solver != "none") input.error("flux", "MacCormack requires none");
        c.maccormackKappa = c.scheme == "maccormack_k0" ? 0 : 1;
        if (input.has("kappa")) c.maccormackKappa=input.number("kappa");
        if (c.maccormackKappa<0) input.error("kappa","must be nonnegative");
        if (c.scheme=="maccormack_k0" && c.maccormackKappa!=0)
            input.error("kappa","maccormack_k0 requires zero");
        const auto alternating=input.optional("alternate","false");
        if (alternating!="true" && alternating!="false") input.error("alternate","expected true or false");
        c.maccormackAlternate=alternating=="true";
    } else if (c.solver != "exact" && c.solver != "hll" && c.solver != "hllc" && c.solver != "roe" && c.solver != "roe_nofix" && c.solver != "roe_raw" && c.solver != "osher") {
        input.error("flux", "unknown or not yet implemented Riemann solver");
    }
    if (input.has("output_format") && input.take("output_format") != "csv")
        input.error("output_format", "only csv is currently supported");
    const std::string reconstruction = highOrder ? c.scheme :
        (c.scheme == "semenov" ? "semenov" : c.scheme == "gk" || c.scheme == "gkr" ? "minmod" : "none");
    if (input.has("recon") && input.take("recon") != reconstruction)
        input.error("recon", "not available for this scheme");
    if (input.has("limiter") && input.take("limiter") != (highOrder ? "none" : reconstruction))
        input.error("limiter", "not available for this scheme");
    if (input.has("time") && input.take("time") != (highOrder ? "rk3" : mac ? "maccormack" : "euler"))
        input.error("time", "ENO/WENO require rk3; other schemes use euler");
    if (highOrder) {
        const auto vars = input.optional("variables", "characteristic");
        if (vars != "characteristic" && vars != "conservative")
            input.error("variables", "expected characteristic or conservative");
        c.characteristic = vars == "characteristic";
        const auto dtMode = input.optional("dt_mode", c.scheme == "weno5" && c.caseName == "smooth" ? "spatial5" : "cfl");
        if (dtMode != "cfl" && dtMode != "spatial5")
            input.error("dt_mode", "expected cfl or spatial5");
        c.spatial5TimeStep = dtMode == "spatial5";
        const auto profile = input.optional("profile_parts", "false");
        if(profile != "true" && profile != "false")
            input.error("profile_parts", "expected true or false");
        c.profileParts = profile == "true";
    }
    for (double t : c.outputTimes)
        if (t < 0 || t > c.endTime) input.error("output_times", "outside time interval");
    lectureInitial(c, input);
    input.finish();
    return c;
}
}
