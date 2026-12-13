/*
 * Copyright 2023 Kurt Motekew
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 */

#include <eom_orbit_printer.h>

#include <iostream>
#include <fstream>
#include <memory>
#include <string>
#include <deque>
#include <unordered_map>
#include <stdexcept>

#include <Eigen/Dense>

#include <phy_const.h>
#include <cal_julian_date.h>
#include <astro_ephemeris.h>
#include <astro_keplerian.h>

#include <eom_command.h>
#include <eom_config.h>

namespace eom_app {


EomOrbitPrinter::EomOrbitPrinter(std::deque<std::string>& tokens,
                                 const EomConfig& cfg)
{
    // Read orbit name, etc.
  using namespace std::string_literals;
  if (tokens.size() != 3) {
    throw std::invalid_argument("EomOrbitPrinter::EomOrbitPrinter() "s +
                                "PrintOrbit requires 3 arguments " +
                                "vs. input " +
                                std::to_string(tokens.size()));
  }

  m_orbit_name = tokens[0];
  tokens.pop_front();
  if (!cfg.pendingOrbit(m_orbit_name)) {
    throw std::invalid_argument("EomOrbitPrinter::EomOrbitPrinter() "s +
                                "Invalid orbit name " + m_orbit_name);
  }
  m_cartesian = true;
  if (tokens[0] == "ECI") {
    m_frame = eom::EphemFrame::eci;
    tokens.pop_front();
  } else if (tokens[0] == "ECF") {
    m_frame = eom::EphemFrame::ecf;
    tokens.pop_front();
  } else if (tokens[0] == "OE") {
    m_frame = eom::EphemFrame::eci;
    m_cartesian = false;
    tokens.pop_front();
  } else {
    throw std::invalid_argument("EomOrbitPrinter::EomOrbitPrinter() "s +
                                "Invalid reference frame " + tokens[0]);
  }
  m_func_name = tokens[0];
  tokens.pop_front();
  m_file_name = m_func_name + ".m";
  m_jdStart = cfg.getStartTime();
  m_jdStop = cfg.getStopTime();
  m_dtOut = cfg.getOutputRate();
}


/*
 * Set ephemeris pointer using m_orbit_name from initialization
 */
void EomOrbitPrinter::validate(const std::unordered_map<
    std::string, std::shared_ptr<eom::Ephemeris>>& ephemerides)
{
  using namespace std::string_literals;
  try {
    m_eph = ephemerides.at(m_orbit_name);
  } catch (const std::out_of_range& oor) {
    throw CmdValidateException("EomOrbitPrinter::validate() "s +
                               "Invalid orbit name in PrintRange: " +
                                m_orbit_name);
  }
}

void EomOrbitPrinter::execute() const
{
  std::ofstream fout(m_file_name);

  if (fout.is_open()) {
    double tot_time {phy_const::tu_per_day*(m_jdStop - m_jdStart)};
    double dt {m_dtOut.getTu()};
    unsigned long int nrec {static_cast<unsigned long int>(tot_time/dt) + 1L};

      // Function header
    fout << "function [gxh, state] = " << m_func_name;
    fout << "\n% Orbit is an EOM generated Matlab/Octave function that";
    fout << "\n% plots a 3D orbit trace in ECI or ECF coordinates";
    fout << "\n%";
    fout << "\n% Outputs:";
    fout << "\n%   gxh    Graphics handle to new image";
    fout << "\n%   state  Nx7 matrix of time, pos, vel, in ECI or ECF";
    fout << "\n%          coordinates, units of DU and DU/TU, or orbital";
    fout << "\n%          ECI orbital elements in DU and radians";
    fout << '\n';

      // Only print OE if not Cartesian and ECI
      // (may add support for longitude of ascending (ECF) node later)
    bool print_oe {false};
    if (!m_cartesian  &&  m_frame == eom::EphemFrame::eci) {
      print_oe = true;
    }
      // Create time and range data
    fout << "\nstate = [";
    fout << std::scientific;
    fout.precision(16);
    for (unsigned long int ii=0UL; ii<nrec; ++ii) {
      if (ii > 0UL) {
        fout << ';';
      }
      double dtnow {ii*dt};
      fout << "\n  " << dtnow << " ";
      eom::JulianDate jdNow {m_jdStart + phy_const::day_per_tu*dtnow};
      Eigen::Matrix<double, 6, 1> state = m_eph->getStateVector(jdNow,
                                                                m_frame);
      if (print_oe) {
        eom::Keplerian kep {state};
        state[0] = kep.getSemimajorAxis();
        state[1] = kep.getEccentricity();
        state[2] = kep.getInclination();
        state[3] = kep.getRaan();
        state[4] = kep.getArgumentOfPerigee();
        state[5] = kep.getTrueAnomaly();
      }
      for (int jj=0; jj<6; ++jj) {
        fout << " " << state(jj);
      }
    }

      // Make the plot and annotate
    std::string coords = "ECI";
    if (m_frame == eom::EphemFrame::ecf) {
      coords = "ECF";
    }
    fout << "\n];";
    fout << "\nn = size(state,1);";
    fout << "\ngxh = figure; hold on;";
    fout << "\nplot3(state(:,2), state(:,3), state(:,4), '.b');";
    fout << "\nscatter3(state(1,2), state(1,3), state(1,4), 'g');";
    fout << "\nscatter3(state(n,2), state(n,3), state(n,4), 'r');";
    fout << "\nscatter3(0, 0, 0, 'b');";
    fout << "\nplot3(state(:,5), state(:,6), state(:,7), '.m');";
    fout << "\nscatter3(state(1,5), state(1,6), state(1,7), 'g');";
    fout << "\nscatter3(state(n,5), state(n,6), state(n,7), 'r');";
    fout << "\nxlabel('X, dX/dT');";
    fout << "\nylabel('Y, dY/dT');";
    fout << "\nzlabel('Z, dZ/dT');";
    fout << "\ntitle('" << coords << " " << m_orbit_name <<
            " on " << m_jdStart.to_dmy_str() << "');";
    fout << "\naxis equal;";
    fout << "\nend\n";
    fout.close();
  } else {
    std::cerr << "\nCan't open " << m_file_name << '\n';
  }


}

}
