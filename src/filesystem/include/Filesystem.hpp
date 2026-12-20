#pragma once
#include <string>
namespace cfd {
class Filesystem {
public:
    std::string read(const std::string& path) const;
    void write(const std::string& path, const std::string& content) const;
};
}
