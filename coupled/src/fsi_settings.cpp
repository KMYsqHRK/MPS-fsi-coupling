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

Eigen::Vector3d MovingWallSettings::displacement(double t) const {
    Eigen::Vector3d d = Eigen::Vector3d::Zero();
    for (int a = 0; a < 3; a++) {
        double tk = 1.0;
        for (double c : polynomial[a]) {
            d[a] += c * tk;
            tk *= t;
        }
    }
    return d;
}

Eigen::Vector3d MovingWallSettings::velocity(double t) const {
    Eigen::Vector3d v = Eigen::Vector3d::Zero();
    for (int a = 0; a < 3; a++) {
        double tk = 1.0; // t^(k-1)
        for (size_t k = 1; k < polynomial[a].size(); k++) {
            v[a] += k * polynomial[a][k] * tk;
            tk *= t;
        }
    }
    return v;
}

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

    if (YAML::Node mw = c["movingWalls"]) {
        for (const auto& w : mw) {
            MovingWallSettings m;
            m.name = get<std::string>(w, "name", "wall" + std::to_string(s.movingWalls.size()));
            if (!w["particles"])
                fail("movingWalls: 'particles' (prof file) is required");
            m.particlesPath = fs::weakly_canonical(dir / w["particles"].as<std::string>());
            if (!fs::exists(m.particlesPath))
                fail("movingWalls: particle file does not exist: " + m.particlesPath.string());
            if (YAML::Node d = w["displacement"]) {
                const char* axes[3] = {"x", "y", "z"};
                for (int a = 0; a < 3; a++)
                    if (d[axes[a]])
                        m.polynomial[a] = d[axes[a]].as<std::vector<double>>();
            }
            m.removeAfter = get<double>(w, "removeAfter", m.removeAfter);
            s.movingWalls.push_back(m);
        }
    }
    if (YAML::Node mon = c["monitors"]) {
        for (const auto& m : mon) {
            MonitorSettings ms;
            ms.name = get<std::string>(m, "name", "monitor" + std::to_string(s.monitors.size()));
            auto pos = m["position"] ? m["position"].as<std::vector<double>>() : std::vector<double>{};
            if (pos.size() < 2 || pos.size() > 3)
                fail("monitors: 'position' must be [x, y] or [x, y, z]");
            ms.position = Eigen::Vector3d(pos[0], pos[1], pos.size() == 3 ? pos[2] : 0.0);
            s.monitors.push_back(ms);
        }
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
