#pragma once

#include "fluid_solid_coupler.hpp"
#include "moving_walls.hpp"
#include "fsi_settings.hpp"

#include "engines.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <vector>

namespace fsi {

/**
 * @brief Macro time loop of the partitioned fluid-structure coupling (docs/method.md)
 *
 * Weak coupling (iterations = 1):
 * @code
 *     push solid(t^n) -> fluid walls;  fluid t^n -> t^{n+1};  F = fluid force;  solid t^n -> t^{n+1} with F
 * @endcode
 * Strong coupling (iterations > 1): fixed-point iterations on the interface force F with Aitken relaxation
 * @code
 *     snapshot fluid(t^n), solid(t^n);  F_0 = fluid force of the previous step
 *     for k = 0, 1, ...:
 *         restore solid(t^n);  solid t^n -> t^{n+1} with F_k
 *         restore fluid(t^n);  push solid(t^{n+1}) -> fluid walls;  fluid t^n -> t^{n+1};  F~ = fluid force
 *         r_k = F~ - F_k;  stop if |r_k| / |F~| < tolerance
 *         F_{k+1} = F_k + w_k r_k   (w_k: Aitken, w_k = -w_{k-1} r_{k-1}.(r_k - r_{k-1}) / |r_k - r_{k-1}|^2)
 * @endcode
 */
class FsiSimulation {
public:
    FsiSimulation(const std::filesystem::path& couplingPath, const std::filesystem::path& outputDirectory);
    void run();

private:
    CouplingSettings coupling;
    fluid::MPS fluidMps;
    elastic::MPS solidMps;
    fluid::Saver fluidSaver;
    elastic::Saver solidSaver;
    FluidSolidCoupler coupler;

    double startTime = 0, time = 0, endTime = 0, dtFluid = 0, dtSolid = 0, outputPeriod = 0;
    int fluidStep = 0, solidStep = 0, fileNumber = 0;
    int wallCflWarnings = 0;
    double maxWallCfl   = 0.0;

    std::vector<int> tipIds; ///< solid particles of the top row (monitor of the tip displacement)
    MovingWalls movingWalls; ///< rigid walls with prescribed motion (e.g. dam-break gate)
    std::vector<std::vector<int>> monitorIds; ///< nearest Elastic particles of each monitor point
    std::ofstream historyCsv;
    std::chrono::system_clock::time_point realStartTime;

    // strong coupling state
    InterfaceForce predictedForce; ///< fluid force of the previous step (predictor of the next step)
    int lastIterations     = 0;    ///< iterations used in the last step
    double lastResidual    = 0.0;  ///< relative interface residual of the last step
    double lastRelaxation  = 1.0;  ///< last (Aitken) relaxation factor
    int nonConvergedSteps  = 0;
    long long totalIterations = 0;

    void stepWeak();
    void stepStrong();
    void advanceSolid();
    void advanceFluid(); ///< moving walls at t^{n+1}, then fluid t^n -> t^{n+1}
    Eigen::Vector3d meanDisplacement(const std::vector<int>& ids) const;
    void save();
    bool saveCondition() const;
    double wallCfl() const;
    void writeHistory();
    void report(double lastStepSeconds);
};

} // namespace fsi
