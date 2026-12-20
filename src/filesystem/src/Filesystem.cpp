#include <Filesystem.hpp>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
namespace cfd {
std::string Filesystem::read(const std::string& path) const {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open input file: " + path);
    std::ostringstream result;
    result << input.rdbuf();
    if (!input.good() && !input.eof()) throw std::runtime_error("cannot read file: " + path);
    return result.str();
}
void Filesystem::write(const std::string& path, const std::string& content) const {
    const auto parent = std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream output(path);
    if (!output) throw std::runtime_error("cannot create output file: " + path);
    output << content;
    if (!output) throw std::runtime_error("cannot write file: " + path);
}
}
