#pragma once

#include "engines.hpp"
#include "fsi_settings.hpp"

#include <Eigen/Dense>
#include <filesystem>
#include <vector>

namespace fsi {

/**
 * @brief Rigid fluid walls with a prescribed motion (coupled.yml `movingWalls`), e.g. the lifted gate of a dam break
 *
 * The particles of each wall are read from a fluid prof file and appended to the fluid particles (after the solid
 * mirrors). Before every fluid step the coupling loop calls apply(t^{n+1}): position = x0 + d(t), velocity = d'(t).
 * After `removeAfter` the particles become Ghost, i.e. they no longer take part in the fluid calculation.
 */
class MovingWalls {
public:
    MovingWalls() = default;

    /**
     * @brief Append the particles of all moving walls to the fluid input
     * @param outputDirectory the prof files are copied to <outputDirectory>/fluid for reproducibility
     */
    void append(
        const std::vector<MovingWallSettings>& settings,
        fluid::Input& fluidInput,
        const std::filesystem::path& outputDirectory
    );

    /// set position and velocity of all moving-wall particles at time t (removes walls after removeAfter)
    void apply(fluid::MPS& fluidMps, double t) const;

    bool empty() const {
        return walls.empty();
    }

private:
    struct Wall {
        MovingWallSettings settings;
        int begin = 0, end = 0; ///< fluid particle ids [begin, end)
        std::vector<Eigen::Vector3d> initialPosition;
    };
    std::vector<Wall> walls;
};

} // namespace fsi
