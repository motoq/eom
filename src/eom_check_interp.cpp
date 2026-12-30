/*
 * Copyright 2026 Kurt Motekew
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 */

#include <eom_check_interp.h>

#include <algorithm>
#include <cmath>
#include <deque>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include <phy_const.h>
#include <utl_units.h>
#include <cal_duration.h>
#include <astro_adams_4th.h>
#include <astro_deq.h>
#include <astro_ecfeci_sys.h>
#include <astro_ephemeris.h>
#include <astro_keplerian.h>
#include <astro_gravity_std.h>
#include <astro_moon_meeus.h>
#include <astro_orbit_def.h>
#include <astro_sp_ephemeris.h>
#include <astro_sun_meeus.h>
#include <astro_third_body_gravity.h>

#include <eom_parse.h>

namespace eom_app {

EomCheckInterp::EomCheckInterp(std::deque<std::string>& tokens,
                               const EomConfig& cfg)
{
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
    // The tool should have options for all supported polynomial types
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

  std::ios saved_cout(nullptr);
  saved_cout.copyfmt(std::cout);

  auto jdStart = std::max(m_eph->getBeginTime(), m_f2i->getBeginTime());
  auto jdStop = std::min(m_eph->getEndTime(), m_f2i->getEndTime());

    // Using state vector at start time gives the analyst the option
    // of using the orbit epoch or some propagated time to init
    // the orbit used to check the polynomial fit
  Eigen::Matrix<double, 6, 1> x = m_eph->getStateVector(jdStart,
                                                        eom::EphemFrame::eci);
    // Update jdStop based on orbit period
  eom::Keplerian kep_oe {x};
  eom::Duration orbit_period {kep_oe.getPeriod(), 1.0_tu};
  jdStop = std::min(jdStop, jdStart + orbit_period);
    // Time needed extends one poly dur past jdStop - pull back jdStop
    // if ecfeci resources are not available
  auto jdTmp = jdStop + m_poly_dur;
  if (m_f2i->getEndTime() < jdTmp) {
    jdStop += m_poly_dur*(-1.0);
  }

  std::cout << "\n\nSampling " << m_orbit_name <<
           "\n  from " << jdStart.to_string() << " to " << jdStop << " ("
            << static_cast<int>(std::round(
                   (jdStop - jdStart)*utl_const::min_per_day)) << " minutes)";


    // Create force model for SP propagator that generates
    // the "truth" ephemeris
    //   - 12x12 gravity model
    //   - Meeus 3rd body Moon
    //   - Meeus 3rd body Sun
    //   - Adams 4th with 15 second fixed step size
  auto forceModel = std::make_unique<eom::GravityStd>(12, 12);
  auto deq = std::make_unique<eom::Deq>(std::move(forceModel), m_f2i);
    // Third body
  auto sunGrav = std::make_unique<eom::ThirdBodyGravity>(
    phy_const::gm_sun,
    std::make_unique<eom::SunMeeus>(m_f2i)
  );
  deq->addForceModel(std::move(sunGrav));
  auto moonGrav = std::make_unique<eom::ThirdBodyGravity>(
    phy_const::gm_moon,
    std::make_unique<eom::MoonMeeus>(m_f2i)
  );
  deq->addForceModel(std::move(moonGrav));

  eom::Duration dt {15.0, phy_const::tu_per_sec};
  auto sp = std::make_unique<eom::Adams4th>(std::move(deq),
                                            dt,
                                            jdStart,
                                            kep_oe.getCartesian());
  auto propagator = std::make_unique<eom::SpEphemeris>(m_orbit_name,
                                                       jdStart,
                                                       jdStop + m_poly_dur,
                                                       m_f2i,
                                                       std::move(sp));

    // Recreate EOM to generate acceleration for Hermite interpolator
  forceModel = std::make_unique<eom::GravityStd>(12, 12);
  deq = std::make_unique<eom::Deq>(std::move(forceModel), m_f2i);
  sunGrav = std::make_unique<eom::ThirdBodyGravity>(
      phy_const::gm_sun,
      std::make_unique<eom::SunMeeus>(m_f2i)
  );
  deq->addForceModel(std::move(sunGrav));
  moonGrav = std::make_unique<eom::ThirdBodyGravity>(
      phy_const::gm_moon,
      std::make_unique<eom::MoonMeeus>(m_f2i)
  );
  deq->addForceModel(std::move(moonGrav));

    // Move poly start at 1/10th poly duration
  auto dt_coarse = m_poly_dur*0.1;
    // Check poly error at 1/100th poly duration
  auto dt_fine = dt_coarse*1.0;
    // Max deviations in position and velocity magnitude
  double dp_max {0.0};
  double dv_max {0.0};

  while (jdStart <= jdStop) {
      // Start and stop times
    auto jd1 = jdStart;
    auto jd2 = jd1 + m_poly_dur;
      // Positions and velocities
    Eigen::Matrix<double, 6, 1> x1 = propagator->getStateVector(
        jd1,
        eom::EphemFrame::eci
    );
    Eigen::Matrix<double, 6, 1> x2 = propagator->getStateVector(
        jd2,
        eom::EphemFrame::eci
    );
      // Velocities (redundant) and accelerations
    Eigen::Matrix<double, 6, 1> dxddx1 = deq->getXdot(jd1, x1);
    Eigen::Matrix<double, 6, 1> dxddx2 = deq->getXdot(jd2, x2);
      // Hermite polynomial
    eom::Hermite2<double, 3> hitp(m_poly_dur.getTu(),
                                  x1.block<3,1>(0,0),
                                  x1.block<3,1>(3,0),
                                  dxddx1.block<3,1>(3,0),
                                  x2.block<3,1>(0,0),
                                  x2.block<3,1>(3,0),
                                  dxddx2.block<3,1>(3,0),
                                  phy_const::epsdt);
    auto jd = jd1;
    while (jd <= jd2) {
      auto dt_tu = phy_const::tu_per_day*(jd - jd1);
      Eigen::Matrix<double, 6, 1> xprop =
          propagator->getStateVector(jd, eom::EphemFrame::eci);
      Eigen::Matrix<double, 3, 1> r = hitp.getPosition(dt_tu);
      Eigen::Matrix<double, 3, 1> v = hitp.getVelocity(dt_tu);
      auto dp = (xprop.block<3,1>(0,0) - r).norm();
      dp_max = std::max(dp_max, dp);
      auto dv = (xprop.block<3,1>(3,0) - v).norm();
      dv_max = std::max(dv_max, dv);
      jd += dt_fine;
    }
    jdStart += dt_coarse;
  }

  std::cout << std::fixed << std::setprecision(2);
  std::cout << "\nUsing " << phy_const::min_per_tu*m_poly_dur.getTu()
            << " minute duration Hermite polynomial";
  std::cout << std::fixed << std::setprecision(6);
  std::cout << "\nMax position error is "
            << phy_const::m_per_du*dp_max << " meters";
  std::cout << "\nMax velocity error is "
            << phy_const::m_per_du*phy_const::tu_per_sec*dv_max << " meter/sec";

  std::cout.copyfmt(saved_cout);
  std::cout << '\n';
  

}

}
