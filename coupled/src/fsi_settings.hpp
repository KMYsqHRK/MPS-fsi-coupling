#pragma once

#include <filesystem>
#include <string>

namespace fsi {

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

    double wallCflWarning      = 0.2; ///< warn if max|v_solid| dt_fluid / l0 exceeds this value
    double solidWaveCflWarning = 0.5; ///< warn if dt_solid * c / l0 exceeds this value (error if > 1)
};

/**
 * @brief Load coupled.yml
 * @param path path to coupled.yml. Relative paths inside are resolved from its directory.
 */
CouplingSettings loadCouplingSettings(const std::filesystem::path& path);

} // namespace fsi
