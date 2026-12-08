//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file species_config.hpp
 * @brief Defines the SpeciesConfig struct used to declare particle species in a Setup.
 */

#pragma once

#include <string>

struct SpeciesConfig {
    std::string name;    // Species name (e.g., "electrons", "ions", "positrons")
    double mass;         // Particle mass
    double charge;       // Particle charge
};
