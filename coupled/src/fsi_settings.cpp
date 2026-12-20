#include "fsi_settings.hpp"

#include <iostream>
#include <yaml-cpp/yaml.h>

namespace fs = std::filesystem;

namespace fsi {

namespace {
[[noreturn]] void fail(const std::string& message) {
    std::cerr << "ERROR (coupled.yml): " << message << std::endl;
    std::exit(-1);
}

template <typename T> T get(const YAML::Node& node, const char* key, const T& fallback) {
    return node[key] ? node[key].as<T>() : fallback;
}
} // namespace

CouplingSettings loadCouplingSettings(const fs::path& path) {
    YAML::Node yaml = YAML::LoadFile(path.string());
    YAML::Node c    = yaml["coupling"];
    if (!c)
        fail("top-level key 'coupling' is missing");

    CouplingSettings s;
    auto dir = path.parent_path();
    if (!c["fluid"] || !c["solid"])
        fail("'coupling.fluid' and 'coupling.solid' are required");
    s.fluidSettingPath = fs::weakly_canonical(dir / c["fluid"].as<std::string>());
    s.solidSettingPath = fs::weakly_canonical(dir / c["solid"].as<std::string>());

    s.substeps     = get<int>(c, "substeps", s.substeps);
    s.endTime      = c["endTime"] ? c["endTime"].as<double>() : (fail("'coupling.endTime' is required"), 0.0);
    s.outputPeriod = c["outputPeriod"] ? c["outputPeriod"].as<double>() : (fail("'coupling.outputPeriod' is required"), 0.0);

    if (YAML::Node ex = c["exchange"]) {
        s.exchangePressure = get<bool>(ex, "pressure", s.exchangePressure);
        s.exchangeViscous  = get<bool>(ex, "viscous", s.exchangeViscous);
        s.pressureForm     = get<std::string>(ex, "pressureForm", s.pressureForm);
    }
    s.iterations      = get<int>(c, "iterations", s.iterations);
    s.forceRelaxation = get<double>(c, "forceRelaxation", s.forceRelaxation);
    if (YAML::Node st = c["strong"]) {
        s.strongTolerance         = get<double>(st, "tolerance", s.strongTolerance);
        s.strongInitialRelaxation = get<double>(st, "initialRelaxation", s.strongInitialRelaxation);
        s.strongAitken            = get<bool>(st, "aitken", s.strongAitken);
        s.strongMaxRelaxation     = get<double>(st, "maxRelaxation", s.strongMaxRelaxation);
    }

    if (YAML::Node chk = c["checks"]) {
        s.wallCflWarning      = get<double>(chk, "wallCflWarning", s.wallCflWarning);
        s.solidWaveCflWarning = get<double>(chk, "solidWaveCflWarning", s.solidWaveCflWarning);
    }

    if (!fs::exists(s.fluidSettingPath))
        fail("fluid setting file does not exist: " + s.fluidSettingPath.string());
    if (!fs::exists(s.solidSettingPath))
        fail("solid setting file does not exist: " + s.solidSettingPath.string());
    if (s.substeps < 1)
        fail("'substeps' must be >= 1");
    if (s.outputPeriod <= 0.0)
        fail("'outputPeriod' must be positive");
    if (s.forceRelaxation <= 0.0 || s.forceRelaxation > 1.0)
        fail("'forceRelaxation' must be in (0, 1]");
    if (s.pressureForm != "symmetric" && s.pressureForm != "reaction")
        fail("'exchange.pressureForm' must be 'symmetric' or 'reaction'");
    if (s.iterations < 1)
        fail("'iterations' must be >= 1");
    if (s.strongTolerance <= 0.0)
        fail("'strong.tolerance' must be positive");
    if (s.strongInitialRelaxation <= 0.0 || s.strongInitialRelaxation > 1.0)
        fail("'strong.initialRelaxation' must be in (0, 1]");
    if (s.strongMaxRelaxation <= 0.0)
        fail("'strong.maxRelaxation' must be positive");

    return s;
}

} // namespace fsi
