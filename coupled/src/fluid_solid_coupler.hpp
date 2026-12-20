#pragma once

#include "engines.hpp"

#include <Eigen/Dense>
#include <vector>

namespace fsi {

/// one force vector per solid particle (index = solid particle id)
using InterfaceForce = std::vector<Eigen::Vector3d>;

/**
 * @brief Data-exchange layer between the fluid engine (MPS-Basic) and the solid engine (MPS_elastic)
 *
 * @details Every solid particle k has a "mirror" Wall particle with fluid id `offset + k` (see docs/method.md).
 * - pushKinematics(): solid position/velocity -> fluid mirror Wall particles
 * - readForce():      fluid pressure force on the mirrors (per solid particle)
 * - applyForce():     force -> solid externalAcceleration (a = F / (rho_s l0^d))
 */
class FluidSolidCoupler {
public:
    FluidSolidCoupler() = default;

    /**
     * @param offset        fluid id of the mirror of solid particle 0
     * @param solidCount    number of solid particles
     * @param solidMass     mass of one solid particle, rho_s * l0^dim (per unit depth in 2D)
     * @param exchangeForce false = one-way coupling (solid moves the fluid, fluid force is not applied)
     */
    FluidSolidCoupler(int offset, int solidCount, double solidMass, bool exchangeForce);

    /**
     * @brief Append mirror Wall particles of all solid particles to the fluid input (before the fluid MPS is built)
     * @return offset (= number of fluid particles before appending)
     */
    static int appendMirrorParticles(fluid::Input& fluidInput, const std::vector<elastic::Particle>& solidParticles);

    /// solid position & velocity -> fluid mirror Wall particles
    void pushKinematics(fluid::MPS& fluidMps, const elastic::MPS& solidMps) const;

    /// fluid force on each solid particle (zero for one-way coupling or mirrors that became Ghost)
    InterfaceForce readForce(const fluid::MPS& fluidMps) const;

    /// force -> solid externalAcceleration (kept constant during the solid sub-steps); remembered for output
    void applyForce(const InterfaceForce& force, elastic::MPS& solidMps);

    /// last applied force
    const InterfaceForce& appliedForce() const {
        return applied_;
    }

    /// total of the last applied force on all solid particles
    Eigen::Vector3d totalForce() const;

    /// number of mirrors that became Ghost in the fluid engine (left the fluid domain)
    int lostMirrorCount(const fluid::MPS& fluidMps) const;

    int offset() const {
        return offset_;
    }
    int solidCount() const {
        return solidCount_;
    }

private:
    int offset_         = 0;
    int solidCount_     = 0;
    double solidMass_   = 1.0;
    bool exchangeForce_ = true;
    InterfaceForce applied_;
};

} // namespace fsi
