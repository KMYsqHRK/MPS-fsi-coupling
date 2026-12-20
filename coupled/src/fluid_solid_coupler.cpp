#include "fluid_solid_coupler.hpp"

namespace fsi {

FluidSolidCoupler::FluidSolidCoupler(int offset, int solidCount, double solidMass, bool exchangeForce)
    : offset_(offset), solidCount_(solidCount), solidMass_(solidMass), exchangeForce_(exchangeForce),
      applied_(solidCount, Eigen::Vector3d::Zero()) {
}

int FluidSolidCoupler::appendMirrorParticles(
    fluid::Input& fluidInput, const std::vector<elastic::Particle>& solidParticles
) {
    int offset            = fluidInput.particles.size();
    double defaultDensity = fluidInput.settings.defaultDensity;
    for (const auto& ps : solidParticles) {
        int id = fluidInput.particles.size();
        fluidInput.particles.add(
            fluid::Particle(id, fluid::ParticleType::Wall, ps.position, ps.velocity, defaultDensity)
        );
    }
    return offset;
}

void FluidSolidCoupler::pushKinematics(fluid::MPS& fluidMps, const elastic::MPS& solidMps) const {
#pragma omp parallel for
    for (int k = 0; k < solidCount_; k++) {
        const auto& ps = solidMps.particles[k];
        auto& pf       = fluidMps.particles[offset_ + k];
        if (pf.type == fluid::ParticleType::Ghost || ps.type == elastic::ParticleType::Ghost)
            continue;
        pf.position = ps.position;
        pf.velocity = ps.velocity; // translational velocity only (particle spin is not transferred)
    }
}

InterfaceForce FluidSolidCoupler::readForce(const fluid::MPS& fluidMps) const {
    InterfaceForce force(solidCount_, Eigen::Vector3d::Zero());
    if (!exchangeForce_)
        return force;
#pragma omp parallel for
    for (int k = 0; k < solidCount_; k++) {
        const auto& pf = fluidMps.particles[offset_ + k];
        if (pf.type == fluid::ParticleType::Wall)
            force[k] = pf.reactionForce;
    }
    return force;
}

void FluidSolidCoupler::applyForce(const InterfaceForce& force, elastic::MPS& solidMps) {
    applied_ = force;
#pragma omp parallel for
    for (int k = 0; k < solidCount_; k++) {
        auto& ps = solidMps.particles[k];
        if (ps.type == elastic::ParticleType::Elastic)
            ps.externalAcceleration = force[k] / solidMass_;
        else
            ps.externalAcceleration.setZero(); // Fixed particles do not move anyway
    }
}

Eigen::Vector3d FluidSolidCoupler::totalForce() const {
    Eigen::Vector3d sum = Eigen::Vector3d::Zero();
    for (const auto& f : applied_)
        sum += f;
    return sum;
}

int FluidSolidCoupler::lostMirrorCount(const fluid::MPS& fluidMps) const {
    int count = 0;
    for (int k = 0; k < solidCount_; k++) {
        if (fluidMps.particles[offset_ + k].type == fluid::ParticleType::Ghost)
            count++;
    }
    return count;
}

} // namespace fsi
