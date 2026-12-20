#pragma once

#include <Eigen/Dense>
#include <array>
#include <filesystem>
#include <limits>
#include <string>
#include <vector>

namespace fsi {

/**
 * @brief Rigid wall with a prescribed motion (e.g. the lifted gate of a dam break), coupled.yml `movingWalls`
 * @details The particles are read from a fluid prof file (types Wall / DummyWall) and appended to the fluid.
 * Their position is x(t) = x0 + d(t) with d_axis(t) = sum_k c_k t^k, their velocity is d'(t).
 * After `removeAfter` they are removed from the fluid calculation (set to Ghost).
 */
struct MovingWallSettings {
    std::string name;
    std::filesystem::path particlesPath;          ///< absolute path of the prof file
    std::array<std::vector<double>, 3> polynomial; ///< coefficients c_0, c_1, ... of the displacement for x, y, z
    double removeAfter = std::numeric_limits<double>::infinity();

    Eigen::Vector3d displacement(double t) const;
    Eigen::Vector3d velocity(double t) const;
};

/// point whose displacement is written to history.csv (average of the nearest Elastic particles)
struct MonitorSettings {
    std::string name;
    Eigen::Vector3d position = Eigen::Vector3d::Zero(); ///< initial position
};

/**
 * @brief Settings of the coupling layer (coupled.yml)
 * @details Physical parameters and dt_fluid are taken from the fluid settings file, material parameters and
 * effective radii from the solid settings file. dt/endTime/outputPeriod of the solid file (and endTime/outputPeriod of
 * the fluid file) are ignored in coupled runs.
 */
struct CouplingSettings {
    std::filesystem::path fluidSettingPath; ///< absolute path of the fluid (MPS-Basic) settings.yml
    std::filesystem::path solidSettingPath; ///< absolute path of the solid (MPS_elastic) settings.yml

    int substeps        = 10;  ///< dt_solid = dt_fluid / substeps
    double endTime      = 0.0; ///< end time of the coupled simulation
    double outputPeriod = 0.0; ///< output period of VTU/prof files

    bool exchangePressure = true;  ///< transfer the pressure force fluid -> solid
    /// "symmetric" (p_i + p_j, default, correct total force) or "reaction" (exact reaction of the fluid's pressure
    /// gradient term; with Implicit it underestimates the force, see MPS::calWallReactionForce)
    std::string pressureForm = "symmetric";
    bool exchangeViscous  = false; ///< (not implemented yet) viscous reaction force

    /// maximum number of outer iterations per fluid step: 1 = weak (staggered) coupling,
    /// > 1 = strong (implicit) coupling with fixed-point iterations on the interface force
    int iterations         = 1;
    double forceRelaxation = 1.0; ///< weak coupling only: F^n = w F_new + (1-w) F^{n-1} (1.0 = no relaxation)

    // strong coupling (iterations > 1)
    double strongTolerance         = 1.0e-3; ///< convergence: |F~ - F| / |F~| < tolerance (Elastic particles)
    double strongInitialRelaxation = 0.5;    ///< relaxation factor of the first iteration
    bool strongAitken              = true;   ///< Aitken dynamic relaxation (false = constant initialRelaxation)
    double strongMaxRelaxation     = 1.0;    ///< upper bound of the Aitken factor

    std::vector<MovingWallSettings> movingWalls; ///< rigid walls with prescribed motion
    std::vector<MonitorSettings> monitors;       ///< displacement monitors of the solid

    double wallCflWarning      = 0.2; ///< warn if max|v_solid| dt_fluid / l0 exceeds this value
    double solidWaveCflWarning = 0.5; ///< warn if dt_solid * c / l0 exceeds this value (error if > 1)
};

/**
 * @brief Load coupled.yml
 * @param path path to coupled.yml. Relative paths inside are resolved from its directory.
 */
CouplingSettings loadCouplingSettings(const std::filesystem::path& path);

} // namespace fsi
