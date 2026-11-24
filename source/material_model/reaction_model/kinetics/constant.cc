/*
  Copyright (C) 2011 - 2026 by the authors of the ASPECT code.

  This file is part of ASPECT.

  ASPECT is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2, or (at your option)
  any later version.

  ASPECT is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with ASPECT; see the file LICENSE.  If not see
  <http://www.gnu.org/licenses/>.
*/

#include <aspect/material_model/reaction_model/kinetics/constant.h>

#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/patterns.h>

namespace aspect
{
  namespace MaterialModel
  {
    namespace ReactionModel
    {
      template <int dim>
      double ConstantReactionRate<dim>::
      net_forward_reaction_rate(const double,
                                const double,
                                const double delta_forward_gibbs_energy,
                                const double cumulative_forward_reaction_progress,
                                const double tolerance_in_reaction_progress,
                                const unsigned int reaction_index) const
      {
        AssertIndexRange(reaction_index, reaction_rates.size());

        if (cumulative_forward_reaction_progress >= 1.0 - tolerance_in_reaction_progress)
          return 0.0;

        const GibbsSign sign = gibbs_signs[reaction_index];
        const bool rate_is_active = sign == GibbsSign::any
                                    || (sign == GibbsSign::positive && delta_forward_gibbs_energy > 0.0)
                                    || (sign == GibbsSign::negative && delta_forward_gibbs_energy < 0.0);
        return rate_is_active ? reaction_rates[reaction_index] : 0.0;
      }

      template <int dim>
      void ConstantReactionRate<dim>::declare_parameters(ParameterHandler &prm)
      {
        prm.enter_subsection("Constant reaction rate");
        {
          prm.declare_entry("Reaction rates",
                            "0.0",
                            Patterns::List(Patterns::Double(), 1, Patterns::List::max_int_value, ","),
                            "Constant net forward reaction rates, one comma-separated entry per reaction assigned to this model. "
                            "Units: 1/s, independent of the global 'Use years instead of seconds' parameter.");
          prm.declare_entry("Gibbs free energy sign",
                            "any",
                            Patterns::List(Patterns::Selection("any|positive|negative"), 1),
                            "Sign of the Gibbs free-energy difference G_B-G_A for which the configured rate is applied. "
                            "With 'any', apply the rate for all Gibbs free-energy differences. "
                            "With 'positive' or 'negative', apply the rate only for strictly positive or negative values, respectively, "
                            "and return zero otherwise. Supply one setting for all reactions assigned to this model "
                            "or one comma-separated setting per reaction.");
        }
        prm.leave_subsection();
      }

      template <int dim>
      void ConstantReactionRate<dim>::parse_parameters(ParameterHandler &prm, const unsigned int n_reactions)
      {
        prm.enter_subsection("Constant reaction rate");
        {
          reaction_rates = Utilities::string_to_double(Utilities::split_string_list(prm.get("Reaction rates"), ','));

          AssertThrow(reaction_rates.size() == n_reactions,
                      ExcMessage("The 'Constant reaction rate/Reaction rates' parameter must have exactly " +
                                 std::to_string(n_reactions) + " comma-separated entries, matching the number of "
                                 "reactions assigned to this kinetics model."));

          const auto sign_names = Utilities::split_string_list(prm.get("Gibbs free energy sign"), ',');
          AssertThrow(sign_names.size() == 1 || sign_names.size() == n_reactions,
                      ExcMessage("The 'Constant reaction rate/Gibbs free energy sign' parameter must have one entry "
                                 "or one comma-separated entry per reaction assigned to this kinetics model."));

          gibbs_signs.resize(n_reactions);
          for (unsigned int reaction = 0; reaction < n_reactions; ++reaction)
            {
              const std::string &name = sign_names[sign_names.size() == 1 ? 0 : reaction];
              if (name == "positive")
                gibbs_signs[reaction] = GibbsSign::positive;
              else if (name == "negative")
                gibbs_signs[reaction] = GibbsSign::negative;
              else
                gibbs_signs[reaction] = GibbsSign::any;
            }
        }
        prm.leave_subsection();
      }
    }
  }
}

namespace aspect
{
  namespace MaterialModel
  {
    namespace ReactionModel
    {
      ASPECT_REGISTER_REACTION_MODEL(
        ConstantReactionRate,
        "Constant reaction rate",
        "A trivial reaction kinetics model that returns a user-specified constant net forward reaction rate for testing purposes.")
    }
  }
}
