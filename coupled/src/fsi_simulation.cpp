#include "fsi_simulation.hpp"

#include "fsi_loader.hpp"


#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>

namespace fs     = std::filesystem;
namespace chrono = std::chrono;
using std::cerr;
using std::cout;
using std::endl;

namespace fsi {

FsiSimulation::FsiSimulation(const fs::path& couplingPath, const fs::path& outputDirectory) {
    FsiInput in = loadFsiInput(couplingPath, outputDirectory);
    coupling    = in.coupling;

    // ----- engines -----
    fluidMps                          = fluid::MPSFactory::create(in.fluid);
    fluidMps.computeWallReactionForce = true;
    fluidMps.wallReactionForceModel   = (coupling.pressureForm == "reaction")
                                            ? fluid::MPS::WallReactionForceModel::GradientReaction
                                            : fluid::MPS::WallReactionForceModel::Symmetric;

    solidMps = elastic::MPS(in.solid);

    dtFluid = in.fluid.settings.dt;
    dtSolid = dtFluid / coupling.substeps;
    // The elastic engine reads settings.dt in rotateParticle / moveParticle / calCourant.
    solidMps.settings.dt = dtSolid;

    startTime    = in.fluid.startTime;
    time         = startTime;
    endTime      = coupling.endTime;
    outputPeriod = coupling.outputPeriod;

    validateCoupledModel(coupling, fluidMps, solidMps, in.mirrorOffset, dtSolid);

    const auto& ss   = solidMps.settings;
    double solidMass = ss.elasticdensity * std::pow(ss.particleDistance, ss.dim);
    coupler          = FluidSolidCoupler(
        in.mirrorOffset, (int) solidMps.particles.size(), solidMass, coupling.exchangePressure
    );
    predictedForce.assign(solidMps.particles.size(), Eigen::Vector3d::Zero());
    lastRelaxation = coupling.strongInitialRelaxation;

    movingWalls = in.movingWalls;

    // displacement monitors: all Elastic particles at the minimum initial distance (e.g. 2 or 4 particles when the
    // point lies between particle rows/columns)
    for (const auto& m : coupling.monitors) {
        double dMin = std::numeric_limits<double>::infinity();
        for (const auto& p : solidMps.particles)
            if (p.type == elastic::ParticleType::Elastic)
                dMin = std::min(dMin, (p.initialposition - m.position).norm());
        std::vector<int> ids;
        for (const auto& p : solidMps.particles)
            if (p.type == elastic::ParticleType::Elastic &&
                (p.initialposition - m.position).norm() <= dMin + 1e-6 * ss.particleDistance)
                ids.push_back(p.id);
        cout << "Monitor '" << m.name << "' at (" << m.position.x() << ", " << m.position.y() << "): " << ids.size()
             << " particle(s), distance " << dMin << " m" << endl;
        if (dMin > ss.particleDistance)
            cerr << "WARNING: monitor '" << m.name << "' is more than l0 away from the solid" << endl;
        monitorIds.push_back(ids);
    }

    // ----- output -----
    fluidSaver = fluid::Saver(outputDirectory / "fluid", in.fluid.settings.outputVtkInBinary);
    solidSaver = elastic::Saver(outputDirectory / "solid");

    // tip monitor: Elastic particles of the top row
    double yTop = -std::numeric_limits<double>::infinity();
    for (const auto& p : solidMps.particles)
        if (p.type == elastic::ParticleType::Elastic)
            yTop = std::max(yTop, p.initialposition.y());
    for (const auto& p : solidMps.particles)
        if (p.type == elastic::ParticleType::Elastic && p.initialposition.y() > yTop - 0.5 * ss.particleDistance)
            tipIds.push_back(p.id);

    historyCsv.open(outputDirectory / "history.csv");
    historyCsv << "step,time,tip_dx,tip_dy,force_x,force_y,fluid_courant,solid_courant,wall_cfl,lost_mirrors,"
                  "iterations,residual,relaxation";
    for (const auto& m : coupling.monitors)
        historyCsv << "," << m.name << "_dx," << m.name << "_dy";
    historyCsv << "\n";

    cout << "dt_fluid=" << dtFluid << " s, substeps=" << coupling.substeps << ", dt_solid=" << dtSolid
         << " s, endTime=" << endTime << " s, outputPeriod=" << outputPeriod << " s" << endl;
    if (coupling.iterations > 1)
        cout << "Strong coupling: max iterations=" << coupling.iterations << ", tolerance=" << coupling.strongTolerance
             << ", initial relaxation=" << coupling.strongInitialRelaxation
             << ", Aitken=" << (coupling.strongAitken ? "on" : "off") << endl;
    else
        cout << "Weak coupling (forceRelaxation=" << coupling.forceRelaxation << ")" << endl;
}

void FsiSimulation::run() {
    cout << endl << "*** START COUPLED SIMULATION ***" << endl;
    realStartTime = chrono::system_clock::now();

    // place the mirrors at t^0 and save the initial state
    coupler.pushKinematics(fluidMps, solidMps);
    movingWalls.apply(fluidMps, time);
    save();
    writeHistory();

    while (time < endTime - 1e-9 * dtFluid) {
        auto stepStart = chrono::system_clock::now();

        if (coupling.iterations > 1)
            stepStrong();
        else
            stepWeak();

        fluidStep++;
        time = startTime + fluidStep * dtFluid;

        double cfl = wallCfl();
        maxWallCfl = std::max(maxWallCfl, cfl);
        if (cfl > coupling.wallCflWarning) {
            if (wallCflWarnings < 10)
                cerr << "WARNING: solid moved " << cfl << " l0 in one fluid step (> " << coupling.wallCflWarning
                     << "). Reduce dt of the fluid." << endl;
            wallCflWarnings++;
        }

        auto stepEnd = chrono::system_clock::now();
        report(chrono::duration_cast<chrono::nanoseconds>(stepEnd - stepStart).count() * 1e-9);
        writeHistory();
        if (saveCondition())
            save();
    }

    auto total = chrono::duration_cast<chrono::seconds>(chrono::system_clock::now() - realStartTime).count();
    cout << endl << "Total simulation time = " << total << " s" << endl;
    cout << "max wall CFL (|v_solid| dt_fluid / l0) = " << maxWallCfl;
    if (wallCflWarnings > 0)
        cout << "  (" << wallCflWarnings << " steps exceeded " << coupling.wallCflWarning << ")";
    cout << endl;
    if (coupling.iterations > 1) {
        cout << "average iterations per step = " << (fluidStep > 0 ? double(totalIterations) / fluidStep : 0.0)
             << ", non-converged steps = " << nonConvergedSteps << endl;
    }
    cout << "*** END COUPLED SIMULATION ***" << endl;
}

void FsiSimulation::advanceSolid() {
    for (int s = 0; s < coupling.substeps; s++) {
        solidMps.stepForward(solidStep); // neighbours are built when solidStep == 0
        solidStep++;
    }
}

void FsiSimulation::advanceFluid() {
    movingWalls.apply(fluidMps, startTime + (fluidStep + 1) * dtFluid);
    fluidMps.stepForward();
}

Eigen::Vector3d FsiSimulation::meanDisplacement(const std::vector<int>& ids) const {
    Eigen::Vector3d d = Eigen::Vector3d::Zero();
    for (int id : ids)
        d += solidMps.particles[id].position - solidMps.particles[id].initialposition;
    return ids.empty() ? d : Eigen::Vector3d(d / (double) ids.size());
}

void FsiSimulation::stepWeak() {
    // 1. solid kinematics (t^n) -> fluid moving walls
    coupler.pushKinematics(fluidMps, solidMps);
    // 2. fluid t^n -> t^{n+1}
    advanceFluid();
    // 3. fluid force -> solid external acceleration (constant during the sub-steps), optional time relaxation
    InterfaceForce fNew = coupler.readForce(fluidMps);
    double w = (fluidStep == 0) ? 1.0 : coupling.forceRelaxation;
    InterfaceForce f(fNew.size());
    for (size_t k = 0; k < fNew.size(); k++)
        f[k] = w * fNew[k] + (1.0 - w) * coupler.appliedForce()[k];
    coupler.applyForce(f, solidMps);
    // 4. solid sub-steps t^n -> t^{n+1}
    advanceSolid();
    lastIterations = 1;
    totalIterations++;
}

void FsiSimulation::stepStrong() {
    const auto fluidSnapshot     = fluidMps.particles;
    const auto solidSnapshot     = solidMps.particles;
    const int solidStepSnapshot  = solidStep;
    const int n                  = coupler.solidCount();

    // residual is evaluated on the movable (Elastic) particles only
    std::vector<char> active(n, 0);
    for (int k = 0; k < n; k++)
        active[k] = (solidSnapshot[k].type == elastic::ParticleType::Elastic);
    auto dot = [&](const InterfaceForce& a, const InterfaceForce& b) {
        double s = 0.0;
        for (int k = 0; k < n; k++)
            if (active[k])
                s += a[k].dot(b[k]);
        return s;
    };

    InterfaceForce f = predictedForce; // predictor: converged fluid force of the previous step
    InterfaceForce r(n), rPrev(n);
    double omega = coupling.strongInitialRelaxation;

    for (int it = 0; it < coupling.iterations; it++) {
        if (it > 0) {
            solidMps.particles = solidSnapshot;
            solidStep          = solidStepSnapshot;
            fluidMps.particles = fluidSnapshot;
        }

        // solid t^n -> t^{n+1} with the current interface force
        coupler.applyForce(f, solidMps);
        advanceSolid();

        // fluid t^n -> t^{n+1} with the walls at the solid's t^{n+1} state
        coupler.pushKinematics(fluidMps, solidMps);
        advanceFluid();
        InterfaceForce fTilde = coupler.readForce(fluidMps);

        for (int k = 0; k < n; k++)
            r[k] = fTilde[k] - f[k];
        double norm    = std::sqrt(dot(fTilde, fTilde));
        double resNorm = std::sqrt(dot(r, r));
        lastResidual   = resNorm / std::max(norm, 1e-12);
        lastIterations = it + 1;
        predictedForce = fTilde;

        if (lastResidual < coupling.strongTolerance)
            break;
        if (it == coupling.iterations - 1) {
            nonConvergedSteps++;
            if (nonConvergedSteps <= 10)
                cerr << "WARNING: strong coupling did not converge at step " << fluidStep + 1
                     << " (residual=" << lastResidual << ")" << endl;
            break; // accept the last (consistent) fluid/solid pair
        }

        // relaxation factor
        if (coupling.strongAitken && it > 0) {
            double num = 0.0, den = 0.0;
            for (int k = 0; k < n; k++) {
                if (!active[k])
                    continue;
                Eigen::Vector3d dr = r[k] - rPrev[k];
                num += rPrev[k].dot(dr);
                den += dr.squaredNorm();
            }
            if (den > 0.0)
                omega = -omega * num / den;
            double maxW = coupling.strongMaxRelaxation;
            if (std::abs(omega) > maxW)
                omega = (omega > 0 ? maxW : -maxW);
            if (std::abs(omega) < 1e-4)
                omega = coupling.strongInitialRelaxation;
        }
        for (int k = 0; k < n; k++)
            f[k] += omega * r[k];
        rPrev = r;
    }
    lastRelaxation = omega;
    totalIterations += lastIterations;
}

void FsiSimulation::save() {
    fluidSaver.save(fluidMps, time);
    solidSaver.save(solidMps, time);
    fileNumber++;
}

bool FsiSimulation::saveCondition() const {
    return time - startTime + 1e-9 * dtFluid >= outputPeriod * double(fileNumber);
}

double FsiSimulation::wallCfl() const {
    double vmax = 0.0;
    for (const auto& p : solidMps.particles)
        if (p.type == elastic::ParticleType::Elastic)
            vmax = std::max(vmax, p.velocity.norm());
    return vmax * dtFluid / solidMps.settings.particleDistance;
}

void FsiSimulation::writeHistory() {
    Eigen::Vector3d tip = meanDisplacement(tipIds);
    Eigen::Vector3d f   = coupler.totalForce();

    char line[512];
    std::snprintf(
        line,
        sizeof(line),
        "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.6e,%.6e,%.6e,%d,%d,%.4e,%.4e",
        fluidStep,
        time,
        tip.x(),
        tip.y(),
        f.x(),
        f.y(),
        fluidMps.courant,
        solidMps.courant,
        wallCfl(),
        coupler.lostMirrorCount(fluidMps),
        lastIterations,
        lastResidual,
        lastRelaxation
    );
    historyCsv << line;
    for (const auto& ids : monitorIds) {
        Eigen::Vector3d d = meanDisplacement(ids);
        std::snprintf(line, sizeof(line), ",%.8e,%.8e", d.x(), d.y());
        historyCsv << line;
    }
    historyCsv << "\n";
    historyCsv.flush();
}

void FsiSimulation::report(double lastStepSeconds) {
    Eigen::Vector3d tip = meanDisplacement(tipIds);
    Eigen::Vector3d f = coupler.totalForce();

    std::printf(
        "%d: t=%.4fs fin=%.2fs last=%.3fs/step out=%dfiles  tip_dx=%.3e  F=(%.3e, %.3e)  Cf=%.2f Cs=%.3f  it=%d res=%.1e\n",
        fluidStep,
        time,
        endTime,
        lastStepSeconds,
        fileNumber,
        tip.x(),
        f.x(),
        f.y(),
        fluidMps.courant,
        solidMps.courant,
        lastIterations,
        lastResidual
    );
    std::fprintf(stderr, "%5d: t=%.4fs\n", fluidStep, time);
}

} // namespace fsi
