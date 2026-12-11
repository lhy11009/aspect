// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2011-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------

#include "common.h"

#include <aspect/material_model/reaction_model/kinetics/cahn1956_eutectoid_decomposition.h>
#include <aspect/material_model/reaction_model/kinetics/cahn1956_interface_controlled_growth.h>
#include <aspect/material_model/reaction_model/kinetics/constant.h>
#include <aspect/material_model/reaction_model/reaction_chain.h>

#include <deal.II/base/parameter_handler.h>
#include <cmath>

TEST_CASE("Constant Reaction Rate Kinetics")
{
  using namespace aspect::MaterialModel::ReactionModel;

  ConstantReactionRate<2> kinetics;

  dealii::ParameterHandler prm;
  kinetics.declare_parameters(prm);

  prm.enter_subsection("Constant reaction rate");
  prm.set("Reaction rates", "1.25, -2.5");
  prm.leave_subsection();

  kinetics.parse_parameters(prm, 2);

  const double tolerance_in_reaction_progress = 0.1;

  CHECK(kinetics.net_forward_reaction_rate(1000.0, 1.0e9, -2000.0, 0.25, tolerance_in_reaction_progress, 0) == Approx(1.25));
  CHECK(kinetics.net_forward_reaction_rate(2000.0, 2.0e9, 3000.0, 0.75, tolerance_in_reaction_progress, 1) == Approx(-2.5));
  CHECK(kinetics.net_forward_reaction_rate(1000.0, 1.0e9, -2000.0, 0.89, tolerance_in_reaction_progress, 0) == Approx(1.25));
  CHECK(kinetics.net_forward_reaction_rate(1000.0, 1.0e9, -2000.0, 0.9, tolerance_in_reaction_progress, 0) == Approx(1.25));
  CHECK(kinetics.net_forward_reaction_rate(2000.0, 2.0e9, 3000.0, 0.91, tolerance_in_reaction_progress, 1) == Approx(-2.5));
}

TEST_CASE("Constant Reaction Rate Gibbs Sign Filter")
{
  using namespace aspect::MaterialModel::ReactionModel;

  ConstantReactionRate<2> kinetics;
  dealii::ParameterHandler prm;
  kinetics.declare_parameters(prm);

  prm.enter_subsection("Constant reaction rate");
  prm.set("Reaction rates", "1.25, -2.5, 3.75");
  const auto set_signs = [&prm](const std::string &signs)
  {
    prm.set("Gibbs free energy sign", signs);
  };
  const auto check_rates = [&kinetics](const unsigned int reaction,
                                       const double negative,
                                       const double zero,
                                       const double positive)
  {
    CHECK(kinetics.net_forward_reaction_rate(1000, 1e9, -1, 0.5, 0.1, reaction) == Approx(negative));
    CHECK(kinetics.net_forward_reaction_rate(1000, 1e9, 0, 0.5, 0.1, reaction) == Approx(zero));
    CHECK(kinetics.net_forward_reaction_rate(1000, 1e9, 1, 0.5, 0.1, reaction) == Approx(positive));
  };

  SECTION("Default applies at all Gibbs energy differences")
  {
    prm.leave_subsection();
    kinetics.parse_parameters(prm, 3);
    check_rates(0, 1.25, 1.25, 1.25);
  }

  SECTION("A single setting applies to every reaction")
  {
    set_signs("negative");
    prm.leave_subsection();
    kinetics.parse_parameters(prm, 3);
    check_rates(0, 1.25, 0, 0);
    check_rates(1, -2.5, 0, 0);
    check_rates(2, 3.75, 0, 0);
  }

  SECTION("Reactions can have different settings")
  {
    set_signs("any, positive, negative");
    prm.leave_subsection();
    kinetics.parse_parameters(prm, 3);
    check_rates(0, 1.25, 1.25, 1.25);
    check_rates(1, 0, 0, -2.5);
    check_rates(2, 3.75, 0, 0);
  }

  SECTION("A partial list is rejected")
  {
    set_signs("any, positive");
    prm.leave_subsection();
    CHECK_THROWS_AS(kinetics.parse_parameters(prm, 3), dealii::ExceptionBase);
  }
}

TEST_CASE("Eutectoid Decomposition Kinetics")
{
  using namespace aspect::MaterialModel::ReactionModel;

  EutectoidDecomposition<2> kinetics;
  dealii::ParameterHandler prm;

  kinetics.declare_parameters(prm);

  prm.enter_subsection("Eutectoid decomposition");
  {
    prm.set("Kinetic prefactors", "2.0e-16");
    prm.set("Activation energies", "300000.0");
  }
  prm.leave_subsection();

  kinetics.parse_parameters(prm, 1);

  const double temperature = 1500.0; // K
  const double pressure = 1.0e9;     // Pa
  const double R = aspect::constants::gas_constant;

  SECTION("Net forward reaction rate calculation")
  {
    const double arrhenius = std::exp(-300000.0 / (R * temperature));

    SECTION("Forward reaction (dG < 0)")
    {
      const double dG_forward = -2000.0;
      const double forward_reaction_progress = 0.2;
      const double reaction_progress = 1.0 - forward_reaction_progress;
      const double therm_factor = -dG_forward * std::abs(dG_forward); // 4.0e6
      const double expected_rate = 2.0e-16 * therm_factor * arrhenius * reaction_progress;

      const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, dG_forward, forward_reaction_progress, 0.0, 0);
      CHECK(computed_rate == Approx(expected_rate));
    }

    SECTION("Forward reaction (dG < 0) from pure reactant")
    {
      const double dG_forward = -2000.0;
      const double forward_reaction_progress = 0.0;
      const double reaction_progress = 1.0 - forward_reaction_progress;
      const double therm_factor = -dG_forward * std::abs(dG_forward); // 4.0e6
      const double expected_rate = 2.0e-16 * therm_factor * arrhenius * reaction_progress;

      const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, dG_forward, forward_reaction_progress, 0.0, 0);
      CHECK(computed_rate == Approx(expected_rate));
    }

    SECTION("Reverse reaction (dG > 0)")
    {
      const double dG_reverse = 2000.0;
      const double forward_reaction_progress = 0.2;
      const double reaction_progress = forward_reaction_progress;
      const double therm_factor = -dG_reverse * std::abs(dG_reverse); // -4.0e6
      const double expected_rate = 2.0e-16 * therm_factor * arrhenius * reaction_progress;

      const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, dG_reverse, forward_reaction_progress, 0.0, 0);
      CHECK(computed_rate == Approx(expected_rate));
    }

    SECTION("Equilibrium (dG = 0)")
    {
      const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, 0.0, 0.5, 0.0, 0);
      CHECK(computed_rate == Approx(0.0));
    }
  }
}

TEST_CASE("Interface Controlled Growth Kinetics")
{
  using namespace aspect::MaterialModel::ReactionModel;

  InterfaceControlledGrowth<2> kinetics;
  dealii::ParameterHandler prm;

  kinetics.declare_parameters(prm);

  prm.enter_subsection("Interface controlled growth");
  {
    prm.set("Kinetic prefactors", "1.0e8");
    prm.set("Activation enthalpies", "200000.0");
    prm.set("Activation volumes", "2.0e-6");
  }
  prm.leave_subsection();

  kinetics.parse_parameters(prm, 1);

  const double temperature = 1600.0; // K
  const double pressure = 2.0e9;     // Pa
  const double R = aspect::constants::gas_constant;

  SECTION("Net forward reaction rate calculation")
  {
    const double arrhenius = std::exp(-(200000.0 + pressure * 2.0e-6) / (R * temperature));

    SECTION("Forward reaction (dG < 0)")
    {
      const double dG_forward = -1500.0;
      const double forward_reaction_progress = 0.5;
      const double reaction_progress = 1.0 - forward_reaction_progress;
      const double therm_factor = 1.0 - std::exp(-std::abs(dG_forward) / (R * temperature));
      const double expected_rate = 1.0e8 * temperature * arrhenius * therm_factor * reaction_progress;

      const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, dG_forward, forward_reaction_progress, 0.0, 0);
      CHECK(computed_rate == Approx(expected_rate));
    }

    SECTION("Forward reaction (dG < 0) from pure reactant")
    {
      const double dG_forward = -1500.0;
      const double forward_reaction_progress = 0.0;
      const double reaction_progress = 1.0 - forward_reaction_progress;
      const double therm_factor = 1.0 - std::exp(-std::abs(dG_forward) / (R * temperature));
      const double expected_rate = 1.0e8 * temperature * arrhenius * therm_factor * reaction_progress;

      const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, dG_forward, forward_reaction_progress, 0.0, 0);
      CHECK(computed_rate == Approx(expected_rate));
    }

    SECTION("Reverse reaction (dG > 0)")
    {
      const double dG_reverse = 1500.0;
      const double forward_reaction_progress = 0.5;
      const double reaction_progress = forward_reaction_progress;
      const double therm_factor = -(1.0 - std::exp(-std::abs(dG_reverse) / (R * temperature)));
      const double expected_rate = 1.0e8 * temperature * arrhenius * therm_factor * reaction_progress;

      const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, dG_reverse, forward_reaction_progress, 0.0, 0);
      CHECK(computed_rate == Approx(expected_rate));
    }

    SECTION("Equilibrium (dG = 0)")
    {
      const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, 0.0, 0.5, 0.0, 0);
      CHECK(computed_rate == Approx(0.0));
    }
  }
}

TEST_CASE("Multiple Reactions Sharing One Kinetics Instance")
{
  using namespace aspect::MaterialModel::ReactionModel;

  InterfaceControlledGrowth<2> kinetics;
  dealii::ParameterHandler prm;

  kinetics.declare_parameters(prm);

  prm.enter_subsection("Interface controlled growth");
  {
    prm.set("Kinetic prefactors", "1.0e8|2.0e8");
    prm.set("Activation enthalpies", "200000.0|250000.0");
    prm.set("Activation volumes", "2.0e-6|3.0e-6");
  }
  prm.leave_subsection();

  kinetics.parse_parameters(prm, 2);

  const double temperature = 1600.0; // K
  const double pressure = 2.0e9;     // Pa
  const double dG = -1500.0;
  const double forward_reaction_progress = 0.5;
  const double R = aspect::constants::gas_constant;

  SECTION("Local index 0 uses the first entry of each list")
  {
    const double arrhenius = std::exp(-(200000.0 + pressure * 2.0e-6) / (R * temperature));
    const double therm_factor = 1.0 - std::exp(-std::abs(dG) / (R * temperature));
    const double expected_rate = 1.0e8 * temperature * arrhenius * therm_factor * forward_reaction_progress;

    const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, dG, forward_reaction_progress, 0.0, 0);
    CHECK(computed_rate == Approx(expected_rate));
  }

  SECTION("Local index 1 uses the second entry of each list")
  {
    const double arrhenius = std::exp(-(250000.0 + pressure * 3.0e-6) / (R * temperature));
    const double therm_factor = 1.0 - std::exp(-std::abs(dG) / (R * temperature));
    const double expected_rate = 2.0e8 * temperature * arrhenius * therm_factor * forward_reaction_progress;

    const double computed_rate = kinetics.net_forward_reaction_rate(temperature, pressure, dG, forward_reaction_progress, 0.0, 1);
    CHECK(computed_rate == Approx(expected_rate));
  }
}

TEST_CASE("Reaction Chain Processing")
{
  using namespace aspect::MaterialModel::ReactionModel;

  dealii::ParameterHandler prm;
  ReactionChain<2> reaction_chain;
  ReactionChain<2>::declare_parameters(prm);

  prm.enter_subsection("Reaction chain");
  {
    prm.set("Kinetic models", "Interface controlled growth|Eutectoid decomposition|Interface controlled growth");
    prm.set("Tolerance in reaction progress", "0.05");

    prm.enter_subsection("Interface controlled growth");
    {
      prm.set("Kinetic prefactors", "7.0e7|7.0e7");
      prm.set("Activation enthalpies", "274e3|274e3");
      prm.set("Activation volumes", "3.3e-6|3.3e-6");
    }
    prm.leave_subsection();

    prm.enter_subsection("Eutectoid decomposition");
    {
      prm.set("Kinetic prefactors", "2.7e-16");
      prm.set("Activation energies", "355e3");
    }
    prm.leave_subsection();
  }
  prm.leave_subsection();

  reaction_chain.parse_parameters(prm);

  SECTION("Clamping cumulative reaction progress within custom tolerance")
  {
    const std::vector<double> xi_raw = {1.04, 0.85, -0.04};
    const std::vector<double> xi_clamped = reaction_chain.clamp_cumulative_progress(xi_raw);

    const std::vector<double> expected = {1.0, 0.85, 0.0};
    compare_vectors_approx(xi_clamped, expected);
  }

  SECTION("Clamping throws on non-physical bounds exceeding tolerance")
  {
    CHECK_THROWS_AS(reaction_chain.clamp_cumulative_progress({1.06, 0.5, 0.1}), dealii::ExceptionBase);
    CHECK_THROWS_AS(reaction_chain.clamp_cumulative_progress({0.8, 0.5, -0.06}), dealii::ExceptionBase);
  }

  SECTION("Clamping throws on non-monotonic values exceeding tolerance")
  {
    CHECK_THROWS_AS(reaction_chain.clamp_cumulative_progress({0.80, 0.87, 0.1}), dealii::ExceptionBase);
  }

  SECTION("Clamping throws on NaN or Inf input")
  {
    const double nan_val = std::numeric_limits<double>::quiet_NaN();
    const double inf_val = std::numeric_limits<double>::infinity();

    CHECK_THROWS_AS(reaction_chain.clamp_cumulative_progress({0.8, nan_val, 0.2}), dealii::ExceptionBase);
    CHECK_THROWS_AS(reaction_chain.clamp_cumulative_progress({inf_val, 0.5, 0.2}), dealii::ExceptionBase);
  }

  SECTION("Phase mass fraction extraction from cumulative progress")
  {
    SECTION("Uniform phase densities (equal volume and mass fractions)")
    {
      // xi = {1.0, 1.0, 0.4}
      // Volume fractions:
      // Phase 0: 1 - 1 = 0.0
      // Phase 1: 1 - 1 = 0.0
      // Phase 2: 1 - 0.4 = 0.6
      // Phase 3: 0.4
      const std::vector<double> xi = {1.0, 1.0, 0.4};
      const std::vector<double> densities = {3300.0, 3300.0, 3300.0, 3300.0};
      const std::vector<double> expected_X = {0.0, 0.0, 0.6, 0.4};

      const std::vector<double> computed_X = reaction_chain.compute_phase_mass_fractions(xi, densities);
      compare_vectors_approx(computed_X, expected_X);
    }

    SECTION("Variable phase densities")
    {
      // xi = {0.8, 0.5, 0.1}
      // Volume fractions: phi = {0.2, 0.3, 0.4, 0.1}
      // Densities: rho = {3200, 3500, 3700, 4100} kg/m^3
      // Mass = {640, 1050, 1480, 410} -> Bulk density = 3580 kg/m^3
      const std::vector<double> xi = {0.8, 0.5, 0.1};
      const std::vector<double> densities = {3200.0, 3500.0, 3700.0, 4100.0};

      const double bulk_density = 0.2 * 3200.0 + 0.3 * 3500.0 + 0.4 * 3700.0 + 0.1 * 4100.0;
      const std::vector<double> expected_X =
      {
        (0.2 * 3200.0) / bulk_density,
        (0.3 * 3500.0) / bulk_density,
        (0.4 * 3700.0) / bulk_density,
        (0.1 * 4100.0) / bulk_density
      };

      const std::vector<double> computed_X = reaction_chain.compute_phase_mass_fractions(xi, densities);
      compare_vectors_approx(computed_X, expected_X);
    }

    SECTION("Single phase boundary limit")
    {
      dealii::ParameterHandler single_prm;
      ReactionChain<2> single_reaction_chain;
      ReactionChain<2>::declare_parameters(single_prm);

      single_prm.enter_subsection("Reaction chain");
      single_prm.set("Kinetic models", "Interface controlled growth");
      single_prm.leave_subsection();
      single_reaction_chain.parse_parameters(single_prm);

      const std::vector<double> xi = {0.3};
      const std::vector<double> densities = {3000.0, 3000.0};
      const std::vector<double> expected_X = {0.7, 0.3};

      const std::vector<double> computed_X = single_reaction_chain.compute_phase_mass_fractions(xi, densities);
      compare_vectors_approx(computed_X, expected_X);
    }

    SECTION("Asserts throw on invalid inputs")
    {
      const std::vector<double> valid_xi = {0.8, 0.5, 0.1};
      const std::vector<double> valid_densities = {3200.0, 3500.0, 3700.0, 4100.0};

      // Empty reaction progress values
      CHECK_THROWS_AS(reaction_chain.compute_phase_mass_fractions({}, valid_densities), dealii::ExceptionBase);

      // Non-positive phase density
      const std::vector<double> zero_density = {3200.0, 0.0, 3700.0, 4100.0};
      CHECK_THROWS_AS(reaction_chain.compute_phase_mass_fractions(valid_xi, zero_density), dealii::ExceptionBase);

      // Non-finite (Inf/NaN) phase density
      const std::vector<double> inf_density = {3200.0, std::numeric_limits<double>::infinity(), 3700.0, 4100.0};
      CHECK_THROWS_AS(reaction_chain.compute_phase_mass_fractions(valid_xi, inf_density), dealii::ExceptionBase);
    }
  }
}

TEST_CASE("Reaction Chain Kinetic Models Parsing")
{
  using namespace aspect::MaterialModel::ReactionModel;

  SECTION("Number of reactions matches the number of entries in 'Kinetic models'")
  {
    dealii::ParameterHandler prm;
    ReactionChain<2> reaction_chain;

    ReactionChain<2>::declare_parameters(prm);

    prm.enter_subsection("Reaction chain");
    {
      prm.set("Kinetic models", "Interface controlled growth|Eutectoid decomposition");
    }
    prm.leave_subsection();

    reaction_chain.parse_parameters(prm);

    REQUIRE(reaction_chain.n_reactions() == 2);
    REQUIRE(reaction_chain.reactions.size() == 2);
    CHECK(reaction_chain.reactions[0].kinetics != nullptr);
    CHECK(reaction_chain.reactions[1].kinetics != nullptr);
    // Distinct model names -> distinct kinetics instances, each the sole (local index 0) user of its instance.
    CHECK(reaction_chain.reactions[0].kinetics != reaction_chain.reactions[1].kinetics);
    CHECK(reaction_chain.reactions[0].local_reaction_index == 0);
    CHECK(reaction_chain.reactions[1].local_reaction_index == 0);
  }

  SECTION("Repeated model name shares one kinetics instance across local indices")
  {
    dealii::ParameterHandler prm;
    ReactionChain<2> reaction_chain;

    ReactionChain<2>::declare_parameters(prm);

    prm.enter_subsection("Reaction chain");
    {
      prm.set("Kinetic models", "Interface controlled growth|Interface controlled growth|Eutectoid decomposition");
      prm.enter_subsection("Interface controlled growth");
      {
        prm.set("Kinetic prefactors", "1.4e4|1.4e4");
        prm.set("Activation enthalpies", "274e3|274e3");
        prm.set("Activation volumes", "3.3e-6|3.3e-6");
      }
      prm.leave_subsection();
      prm.enter_subsection("Eutectoid decomposition");
      {
        prm.set("Kinetic prefactors", "1.6e-3");
        prm.set("Activation energies", "355e3");
      }
      prm.leave_subsection();
    }
    prm.leave_subsection();

    reaction_chain.parse_parameters(prm);

    REQUIRE(reaction_chain.n_reactions() == 3);
    // The two "Interface controlled growth" reactions share one instance, with consecutive local indices.
    CHECK(reaction_chain.reactions[0].kinetics == reaction_chain.reactions[1].kinetics);
    CHECK(reaction_chain.reactions[0].local_reaction_index == 0);
    CHECK(reaction_chain.reactions[1].local_reaction_index == 1);
    // The "Eutectoid decomposition" reaction gets its own instance.
    CHECK(reaction_chain.reactions[2].kinetics != reaction_chain.reactions[0].kinetics);
    CHECK(reaction_chain.reactions[2].local_reaction_index == 0);
  }

  SECTION("Default 'Kinetic models' declared in parameters")
  {
    dealii::ParameterHandler prm;
    ReactionChain<2>::declare_parameters(prm);

    prm.enter_subsection("Reaction chain");
    const std::string parsed_default = prm.get("Kinetic models");
    prm.leave_subsection();

    CHECK(parsed_default.empty());

    ReactionChain<2> reaction_chain;
    // A standalone chain requires a model. ViscoPlastic skips chain parsing
    // entirely when there are no reaction-progress fields.
    CHECK_THROWS_WITH(reaction_chain.parse_parameters(prm),
                      Contains("must contain at least one entry"));
  }

  SECTION("Constant kinetics parses and evaluates without a simulator")
  {
    dealii::ParameterHandler prm;
    ReactionChain<2>::declare_parameters(prm);
    prm.enter_subsection("Reaction chain");
    prm.set("Kinetic models", "Constant reaction rate|Constant reaction rate");
    prm.enter_subsection("Constant reaction rate");
    prm.set("Reaction rates", "1.25, -2.5");
    prm.leave_subsection();
    prm.leave_subsection();

    ReactionChain<2> reaction_chain;
    reaction_chain.parse_parameters(prm);
    REQUIRE(reaction_chain.n_reactions() == 2);
    CHECK(reaction_chain.reactions[0].kinetics == reaction_chain.reactions[1].kinetics);
    CHECK(reaction_chain.net_forward_reaction_rate(1000.0, 1e9, 0.0, 0.25, 0) == Approx(1.25));
    CHECK(reaction_chain.net_forward_reaction_rate(1000.0, 1e9, 0.0, 0.25, 1) == Approx(-2.5));
    CHECK(reaction_chain.net_forward_reaction_rate(1000.0, 1e9, 0.0, 0.95, 0) == Approx(1.25));
  }

  SECTION("Kinetics can use the consumed phase fraction")
  {
    dealii::ParameterHandler prm;
    ReactionChain<2>::declare_parameters(prm);
    prm.enter_subsection("Reaction chain");
    prm.set("Kinetic models", "Interface controlled growth|Interface controlled growth");
    prm.enter_subsection("Interface controlled growth");
    prm.set("Kinetic prefactors", "1|2");
    prm.set("Activation enthalpies", "0|0");
    prm.set("Activation volumes", "0|0");
    prm.leave_subsection();
    prm.leave_subsection();

    const double temperature = 1000.0;
    const double gibbs_magnitude = 10000.0;
    const double rate_factor = temperature * (1.0 - std::exp(-gibbs_magnitude / (aspect::constants::gas_constant * temperature)));
    const std::vector<double> progress = {0.6, 0.2};

    ReactionChain<2> chain;
    chain.parse_parameters(prm);
    CHECK(chain.net_forward_reaction_rate(temperature, 0.0, -gibbs_magnitude, progress, 1) == Approx(2.0 * rate_factor * 0.8));
    CHECK(chain.net_forward_reaction_rate(temperature, 0.0, gibbs_magnitude, progress, 0) == Approx(-rate_factor * 0.6));

    prm.enter_subsection("Reaction chain");
    prm.set("Use adjacent phase fractions for kinetics", "true");
    prm.leave_subsection();
    chain.parse_parameters(prm);

    CHECK(chain.net_forward_reaction_rate(temperature, 0.0, -gibbs_magnitude, progress, 0) == Approx(rate_factor * 0.4));
    CHECK(chain.net_forward_reaction_rate(temperature, 0.0, -gibbs_magnitude, progress, 1) == Approx(2.0 * rate_factor * 0.4));
    CHECK(chain.net_forward_reaction_rate(temperature, 0.0, gibbs_magnitude, progress, 0) == Approx(-rate_factor * 0.4));
    CHECK(chain.net_forward_reaction_rate(temperature, 0.0, gibbs_magnitude, progress, 1) == Approx(-2.0 * rate_factor * 0.2));

    const std::vector<double> no_intermediate_phase = {0.2, 0.2};
    CHECK(chain.net_forward_reaction_rate(temperature, 0.0, -gibbs_magnitude, no_intermediate_phase, 1) == 0.0);
    CHECK(chain.net_forward_reaction_rate(temperature, 0.0, gibbs_magnitude, no_intermediate_phase, 0) == 0.0);
  }

  SECTION("Parsing throws on invalid 'Tolerance in reaction progress'")
  {
    SECTION("Tolerance >= 1.0 throws")
    {
      dealii::ParameterHandler prm;
      ReactionChain<2> reaction_chain;
      ReactionChain<2>::declare_parameters(prm);

      prm.enter_subsection("Reaction chain");
      {
        prm.set("Tolerance in reaction progress", "1.0");
      }
      prm.leave_subsection();

      CHECK_THROWS_AS(reaction_chain.parse_parameters(prm), dealii::ExceptionBase);
    }
  }
}
