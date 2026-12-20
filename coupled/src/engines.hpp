#pragma once

/**
 * @file engines.hpp
 * @brief Headers of the two engines and the short names used by the coupling layer
 *
 * - MPS-Basic (fluid) declares its classes in the global namespace.
 * - MPS_elastic (solid) declares its classes in namespace mps::elastic.
 * Both engines use the same class names (MPS, Particle, Settings, Loader, Saver, ...), so the coupling layer
 * always qualifies them as fluid::X or elastic::X. Engine headers are included with their repository path
 * because the header file names are also the same.
 */

#include "MPS-Basic/src/input.hpp"
#include "MPS-Basic/src/loader.hpp"
#include "MPS-Basic/src/mps.hpp"
#include "MPS-Basic/src/mps_factory.hpp"
#include "MPS-Basic/src/particle.hpp"
#include "MPS-Basic/src/saver.hpp"

#include "MPS_elastic/src/input.hpp"
#include "MPS_elastic/src/loader.hpp"
#include "MPS_elastic/src/mps.hpp"
#include "MPS_elastic/src/particle.hpp"
#include "MPS_elastic/src/saver.hpp"

namespace fsi {

/// fluid engine (MPS-Basic, global namespace)
namespace fluid {
using ::Input;
using ::Loader;
using ::MPS;
using ::MPSFactory;
using ::Particle;
using ::ParticleType;
using ::Saver;
} // namespace fluid

/// solid engine (MPS_elastic)
namespace elastic = mps::elastic;

} // namespace fsi
