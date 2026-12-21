#pragma once
#include <IO.hpp>
#include <memory>
#include <optional>
namespace cfd {
class CFDToolkit {
public:
    explicit CFDToolkit(RunConfig config);
    ~CFDToolkit();
    CFDToolkit(const CFDToolkit&) = delete;
    CFDToolkit& operator=(const CFDToolkit&) = delete;
    ResultMetrics run();
private:
    class Implementation;
    std::unique_ptr<Implementation> implementation_;
    std::optional<RunConfig> scalarConfig_;
};
}
