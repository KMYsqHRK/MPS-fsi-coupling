#pragma once

#include "fsi_settings.hpp"
#include "fluid_solid_coupler.hpp"
#include "moving_walls.hpp"

#include "engines.hpp"

#include <filesystem>

namespace fsi {

/**
 * @brief Inputs of both engines, already combined (fluid particles + solid mirrors)
 */
struct FsiInput {
    CouplingSettings coupling;
    /// fluid particles [0, mirrorOffset) + mirror Wall particles [mirrorOffset, mirrorOffset + nSolid)
    /// + moving-wall particles
    fluid::Input fluid;
    elastic::Input solid; ///< solid particles (Fixed / Elastic)
    int mirrorOffset = 0;
    MovingWalls movingWalls;
};

/**
 * @brief Load coupled.yml and the inputs of both engines
 * @details Output layout: <out>/coupled.yml, <out>/fluid/{settings.yml, *.prof, vtu/, prof/, csv/},
 * <out>/solid/{settings.yml, *.prof, vtu/, prof/}
 */
FsiInput loadFsiInput(const std::filesystem::path& couplingPath, const std::filesystem::path& outputDirectory);

/**
 * @brief Start-up checks of the coupled model. Exits on fatal errors, prints warnings.
 * @param dtSolid  dt of the solid sub-steps
 */
void validateCoupledModel(
    const CouplingSettings& coupling,
    const fluid::MPS& fluidMps,
    const elastic::MPS& solidMps,
    int mirrorOffset,
    double dtSolid
);

} // namespace fsi
