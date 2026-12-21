#include "fsi_loader.hpp"


#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

namespace fs = std::filesystem;
using std::cerr;
using std::cout;
using std::endl;

namespace fsi {

namespace {
int errorCount = 0;

void error(const std::string& message) {
    cerr << "ERROR (coupling check): " << message << endl;
    cout << "ERROR (coupling check): " << message << endl;
    errorCount++;
}

void warning(const std::string& message) {
    cerr << "WARNING (coupling check): " << message << endl;
    cout << "WARNING (coupling check): " << message << endl;
}

template <typename DomainT> bool inside(const DomainT& d, const Eigen::Vector3d& p, double margin = 0.0) {
    return d.xMin + margin <= p.x() && p.x() <= d.xMax - margin && d.yMin + margin <= p.y() &&
           p.y() <= d.yMax - margin && d.zMin <= p.z() && p.z() <= d.zMax;
}
} // namespace

FsiInput loadFsiInput(const fs::path& couplingPath, const fs::path& outputDirectory) {
    FsiInput in;
    in.coupling = loadCouplingSettings(couplingPath);

    fs::create_directories(outputDirectory / "fluid");
    fs::create_directories(outputDirectory / "solid");
    auto copiedCoupling = outputDirectory / couplingPath.filename();
    if (fs::exists(copiedCoupling)) {
        cerr << "file " << copiedCoupling << " already exists in the output directory" << endl;
        std::exit(-1);
    }
    fs::copy_file(couplingPath, copiedCoupling);

    fluid::Loader fluidLoader;
    in.fluid = fluidLoader.load(in.coupling.fluidSettingPath, outputDirectory / "fluid");

    elastic::Loader solidLoader;
    in.solid = solidLoader.load(in.coupling.solidSettingPath, outputDirectory / "solid");

    in.mirrorOffset = FluidSolidCoupler::appendMirrorParticles(in.fluid, in.solid.particles);

    cout << "Fluid particles : " << in.mirrorOffset << endl;
    cout << "Solid particles : " << in.solid.particles.size() << " (mirrored to fluid ids " << in.mirrorOffset
         << ".." << in.fluid.particles.size() - 1 << " as Wall)" << endl;
    in.movingWalls.append(in.coupling.movingWalls, in.fluid, outputDirectory);

    if (std::abs(in.fluid.startTime - in.solid.startTime) > 1e-12) {
        warning(
            "start time differs between fluid prof (" + std::to_string(in.fluid.startTime) + ") and solid prof (" +
            std::to_string(in.solid.startTime) + "). The fluid start time is used."
        );
    }
    return in;
}

void validateCoupledModel(
    const CouplingSettings& coupling,
    const fluid::MPS& fluidMps,
    const elastic::MPS& solidMps,
    int mirrorOffset,
    double dtSolid
) {
    const auto& fs_ = fluidMps.settings;
    const auto& ss  = solidMps.settings;
    const double l0 = fs_.particleDistance;

    // dimension
    if (fs_.dim != ss.dim)
        error("dim differs (fluid " + std::to_string(fs_.dim) + ", solid " + std::to_string(ss.dim) + ")");
    if (ss.dim != 2)
        error("only dim = 2 is supported (the elastic engine rotates particles about the z axis only)");

    // particle distance
    if (std::abs(fs_.particleDistance - ss.particleDistance) > 1e-9 * l0)
        error("particleDistance differs (fluid " + std::to_string(fs_.particleDistance) + ", solid " +
              std::to_string(ss.particleDistance) + ")");

    // gravity (fluid gravity after normAndAngle conversion)
    if ((fluidMps.gravity - ss.gravity).norm() > 1e-9 * std::max(1.0, fluidMps.gravity.norm())) {
        error("gravity differs between fluid and solid settings");
    }

    // domains: all solid particles must be inside both domains (otherwise they become Ghost)
    int outFluid = 0, nearFluidBoundary = 0, outSolid = 0;
    for (const auto& ps : solidMps.particles) {
        if (!inside(fs_.domain, ps.position))
            outFluid++;
        else if (!inside(fs_.domain, ps.position, fs_.reMax))
            nearFluidBoundary++;
        if (!inside(ss.domain, ps.position))
            outSolid++;
    }
    if (outFluid > 0)
        error(std::to_string(outFluid) + " solid particles are outside of the fluid domain");
    if (outSolid > 0)
        error(std::to_string(outSolid) + " solid particles are outside of the solid domain");
    if (nearFluidBoundary > 0)
        warning(std::to_string(nearFluidBoundary) +
                " solid particles are within reMax of the fluid domain boundary. Leave room for the deformation.");

    // overlap between fluid-prof particles and mirrors (distance 0 breaks the weight function)
    int overlaps   = 0;
    double minDist = std::numeric_limits<double>::infinity();
    for (int i = 0; i < mirrorOffset; i++) {
        const auto& pi = fluidMps.particles[i];
        if (pi.type == fluid::ParticleType::Ghost)
            continue;
        for (const auto& ps : solidMps.particles) {
            double d = (pi.position - ps.position).norm();
            minDist  = std::min(minDist, d);
            if (d < 0.5 * l0)
                overlaps++;
        }
    }
    if (overlaps > 0)
        error(std::to_string(overlaps) +
              " fluid-prof particles are closer than 0.5 l0 to solid particles. Remove fluid wall particles that "
              "overlap the solid (e.g. floor particles under the clamped rows).");
    cout << "Min. distance fluid-prof <-> solid = " << minDist / l0 << " l0" << endl;

    // solid elastic-wave CFL: dt_s < l0 / c, c = sqrt((lambda + 2 mu) / rho_s)
    double c     = std::sqrt((ss.lame1 + 2.0 * ss.lame2) / ss.elasticdensity);
    double ratio = dtSolid * c / l0;
    double muStd = ss.elasticratio / (2.0 * (1.0 + ss.poissonratio));
    cout << "Solid: E=" << ss.elasticratio << " nu=" << ss.poissonratio << " rho=" << ss.elasticdensity
         << "  lambda=" << ss.lame1 << " mu=" << ss.lame2 << endl;
    cout << "Solid wave speed c=" << c << " m/s, dt_solid=" << dtSolid << " s, dt_solid*c/l0=" << ratio << endl;
    if (std::abs(ss.lame2 - muStd) > 1e-6 * muStd)
        warning("the elastic engine's mu (lame2) differs from E/(2(1+nu)) = " + std::to_string(muStd) +
                ". The MPS_elastic version in use predates the shear-modulus fix (MPS_elastic PR #1).");
    if (ratio > 1.0)
        error("solid time step violates the elastic-wave CFL condition. Increase 'substeps' to at least " +
              std::to_string((int) std::ceil(fs_.dt * c / l0 / coupling.solidWaveCflWarning)));
    else if (ratio > coupling.solidWaveCflWarning)
        warning("dt_solid*c/l0 = " + std::to_string(ratio) + " is larger than " +
                std::to_string(coupling.solidWaveCflWarning) + ". Consider increasing 'substeps'.");

    if (coupling.exchangeViscous)
        warning("exchange.viscous is not implemented yet and is ignored (only the pressure force is exchanged).");
    if (!coupling.exchangePressure)
        warning("exchange.pressure is false: one-way coupling (the solid moves the fluid but feels no fluid force).");

    cout << "NOTE: dt/endTime/outputPeriod of the solid settings and endTime/outputPeriod of the fluid settings are "
            "ignored (coupled.yml is used)."
         << endl;

    if (errorCount > 0) {
        cerr << errorCount << " coupling check error(s). Abort." << endl;
        std::exit(-1);
    }
}

} // namespace fsi
