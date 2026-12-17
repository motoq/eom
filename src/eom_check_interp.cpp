/*
 * Copyright 2026 Kurt Motekew
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 */

#include <eom_check_interp.h>

#include <algorithm>
#include <deque>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include <utl_units.h>
#include <astro_ephemeris.h>
#include <astro_keplerian.h>

#include <eom_parse.h>

namespace eom_app {

EomCheckInterp::EomCheckInterp(std::deque<std::string>& tokens,
                               const EomConfig& cfg)
{
  // starlette Hermite Minutes 2
  using namespace std::string_literals;

  if (tokens.size() != 4) {
    throw std::invalid_argument("EomCheckInterp::EomCheckInterp() "s +
                                "CheckInterpolation requires 4 arguments " +
                                "vs. input " +
                                std::to_string(tokens.size()));
  }

  m_orbit_name = tokens[0];
  tokens.pop_front();
  if (!cfg.pendingOrbit(m_orbit_name)) {
    throw std::invalid_argument("EomCheckInterp::EomCheckInterp() "s +
                                "Invalid orbit name " + m_orbit_name);
  }

    // Poly type is just a placeholder for now
  if (tokens[0] != "Hermite") {
    throw std::invalid_argument("EomCheckInterp::EomCheckInterp() "s +
                                "Invalid nterpolation type  " + tokens[0]);
  }
  tokens.pop_front();

  try {
    m_poly_dur = parse_duration(tokens);
  } catch (const std::invalid_argument& ia) {
    throw std::invalid_argument(
        "EomCheckInterp::EomCheckInterp() "s + ia.what()
    );
  }
}


void EomCheckInterp::validate(const std::unordered_map<
    std::string, std::shared_ptr<eom::Ephemeris>>&)
{
}

void EomCheckInterp::validate(const std::unordered_map<
      std::string, std::shared_ptr<eom::Ephemeris>>& ephemerides,
      const std::vector<eom::OrbitDef>&,
      std::shared_ptr<const eom::EcfEciSys> ecfeciSys)
{
  using namespace std::string_literals;
  
  m_f2i = std::move(ecfeciSys);
  try {
    m_eph = ephemerides.at(m_orbit_name);
  } catch (const std::out_of_range& oor) {
    throw CmdValidateException("EomCheckInterp::validate() "s +
                               "Invalid orbit name in PrintEphemeris: " +
                               m_orbit_name);
  }
}


void EomCheckInterp::execute() const
{
  using namespace utl_units;

  auto jdStart = std::max(m_eph->getBeginTime(), m_f2i->getBeginTime());
  auto jdStop = std::min(m_eph->getEndTime(), m_f2i->getEndTime());

  Eigen::Matrix<double, 6, 1> x = m_eph->getStateVector(jdStart,
                                                        eom::EphemFrame::eci);
  eom::Keplerian kep_oe {x};
  eom::Duration sim_dur {kep_oe.getPeriod(), 1.0_tu};
  jdStop = std::min(jdStop, jdStart + sim_dur);

  std::cout << "\n\nChecking " << m_orbit_name << '\n' << kep_oe <<
           "\n  from "
            << jdStart.to_string() << " to " << jdStop
            << " (" << (jdStop - jdStart)*utl_const::min_per_day
            << " minutes)";

}

}
