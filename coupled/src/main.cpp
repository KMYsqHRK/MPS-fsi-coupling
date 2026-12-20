#include "fsi_simulation.hpp"

#include <argparse/argparse.hpp>
#include <filesystem>
#include <iostream>

namespace fs = std::filesystem;

/**
 * @brief entry point of the coupled fluid-structure simulation
 * @details usage: fsi --setting coupled.yml --output result/elastic_gate
 */
int main(int argc, char** argv) {
    argparse::ArgumentParser program("fsi");
    program.add_argument("-s", "--setting").required().help("path to coupled.yml");
    program.add_argument("-o", "--output").required().help("path to output directory (created if missing)");

    try {
        program.parse_args(argc, argv);
    } catch (const std::exception& err) {
        std::cerr << err.what() << std::endl << program;
        return -1;
    }

    auto settingPath     = fs::path(program.get<std::string>("--setting"));
    auto outputDirectory = fs::path(program.get<std::string>("--output"));
    if (!fs::exists(settingPath)) {
        std::cerr << "ERROR: The setting file " << settingPath << " does not exist" << std::endl;
        return -1;
    }
    fs::create_directories(outputDirectory);
    std::cout << "Setting file: " << settingPath << std::endl << "Output directory: " << outputDirectory << std::endl;

    fsi::FsiSimulation simulation(fs::absolute(settingPath), outputDirectory);
    simulation.run();
    return 0;
}
