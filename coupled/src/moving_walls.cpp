#include "moving_walls.hpp"

#include <fstream>
#include <iostream>

namespace fs = std::filesystem;

namespace fsi {

void MovingWalls::append(
    const std::vector<MovingWallSettings>& settings, fluid::Input& fluidInput, const fs::path& outputDirectory
) {
    const double density = fluidInput.settings.defaultDensity;
    for (const auto& s : settings) {
        std::ifstream ifs(s.particlesPath);
        if (ifs.fail()) {
            std::cerr << "ERROR: cannot read moving wall file " << s.particlesPath << std::endl;
            std::exit(-1);
        }
        // fluid prof format: time, number of particles, then "type x y z vx vy vz" per line
        double time = 0.0;
        int count   = 0;
        ifs >> time >> count;

        Wall w;
        w.settings = s;
        w.begin    = fluidInput.particles.size();
        for (int i = 0; i < count; i++) {
            int type = 0;
            Eigen::Vector3d pos, vel;
            ifs >> type >> pos.x() >> pos.y() >> pos.z() >> vel.x() >> vel.y() >> vel.z();
            if (ifs.fail()) {
                std::cerr << "ERROR: moving wall file " << s.particlesPath << " ends after " << i << " of " << count
                          << " particles" << std::endl;
                std::exit(-1);
            }
            auto t = static_cast<fluid::ParticleType>(type);
            if (t != fluid::ParticleType::Wall && t != fluid::ParticleType::DummyWall) {
                std::cerr << "ERROR: moving wall '" << s.name << "': particle " << i
                          << " is not Wall (2) or DummyWall (3)" << std::endl;
                std::exit(-1);
            }
            int id = fluidInput.particles.size();
            fluidInput.particles.add(fluid::Particle(id, t, pos, Eigen::Vector3d::Zero(), density));
            w.initialPosition.push_back(pos);
        }
        w.end = fluidInput.particles.size();

        auto copied = outputDirectory / "fluid" / s.particlesPath.filename();
        if (!fs::exists(copied))
            fs::copy_file(s.particlesPath, copied);

        std::cout << "Moving wall '" << s.name << "': " << count << " particles (fluid ids " << w.begin << ".."
                  << w.end - 1 << "), removed after t=" << s.removeAfter << " s" << std::endl;
        walls.push_back(std::move(w));
    }
}

void MovingWalls::apply(fluid::MPS& fluidMps, double t) const {
    for (const auto& w : walls) {
        const bool remove = t > w.settings.removeAfter;
        const Eigen::Vector3d d = w.settings.displacement(t);
        const Eigen::Vector3d v = w.settings.velocity(t);
#pragma omp parallel for
        for (int id = w.begin; id < w.end; id++) {
            auto& p = fluidMps.particles[id];
            if (p.type == fluid::ParticleType::Ghost)
                continue;
            if (remove) {
                p.type = fluid::ParticleType::Ghost;
                p.velocity.setZero();
                continue;
            }
            p.position = w.initialPosition[id - w.begin] + d;
            p.velocity = v;
        }
    }
}

} // namespace fsi
