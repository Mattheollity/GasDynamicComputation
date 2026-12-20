#pragma once
#include <cfd/io/IO.hpp>
#include <memory>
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
};
}
