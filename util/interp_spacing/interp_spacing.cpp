/*
 * Copyright 2026 Kurt Motekew
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 */

#include <algorithm>
#include <array>
#include <iostream>
#include <memory>
#include <string>

#include <Eigen/Dense>

#include <utl_const.h>
#include <utl_units.h>
#include <phy_const.h>

#include <cal_duration.h>
#include <cal_greg_date.h>
#include <cal_julian_date.h>
#include <astro_adams_4th.h>
#include <astro_deq.h>
#include <astro_ecfeci_sys.h>
#include <astro_gravity_std.h>
#include <astro_keplerian.h>
#include <astro_moon_meeus.h>
#include <astro_sp_ephemeris.h>
#include <astro_sun_meeus.h>
#include <astro_third_body_gravity.h>

/**
 * Test max error for a given orbit based on the length of the 

 * Run as
 *
 *   $ ./interp_spacing <poly_dur_minutes>
 *
 * where <poly_dur_minutes> is optional, representing the number of minutes
 */
int main(int argc, char* argv[])
{
  using namespace utl_units;

  double smaj {7000.0_km};
  double ecc {0.001};
  double inc {50.0_deg};
  double poly_dur_minutes {2.0};
  if (argc == 5) {
    try {
      smaj= phy_const::du_per_km*std::stod(argv[1]);
      ecc = std::stod(argv[2]);
      inc = utl_const::rad_per_deg*std::stod(argv[3]);
      poly_dur_minutes = std::stod(argv[4]);
    } catch (const std::invalid_argument&) {
      std::cerr << "\n\nInvalid input parameters\n";
      return 0;
    }
  } else if (argc != 1) {
    std::cerr << "\n\nProper use is:";
    std::cerr << argv[0] <<  " semimajor_km ecc inc_deg poly_dur_minutes";
    return 0;
  }

    // Create ECFECI service over period of interest
  const eom::GregDate gd {2026, 1, 1};
  eom::JulianDate jdStart {gd};
  eom::JulianDate jdStop = jdStart + 1.0;
  const eom::Duration f2iRate {1.0, phy_const::tu_per_day};
  auto f2i = std::make_shared<eom::EcfEciSys>(jdStart,
                                              jdStop,
                                              f2iRate,
                                              nullptr);

    // Orbit: 600 km alt (1 DU 
  std::array<double, 6> oe = {smaj, ecc, inc, 0.0, 0.0, 0.0};
  eom::Keplerian kep_oe {oe};


    // Create force model for SP propagator that generates
    // the "truth" ephemeris
  auto forceModel = std::make_unique<eom::GravityStd>(12, 12);
  auto deq = std::make_unique<eom::Deq>(std::move(forceModel), f2i);
    // Third body
  auto sunGrav = std::make_unique<eom::ThirdBodyGravity>(
    phy_const::gm_sun,
    std::make_unique<eom::SunMeeus>(f2i)
  );
  deq->addForceModel(std::move(sunGrav));
  auto moonGrav = std::make_unique<eom::ThirdBodyGravity>(
    phy_const::gm_moon,
    std::make_unique<eom::MoonMeeus>(f2i)
  );
  deq->addForceModel(std::move(moonGrav));

  eom::Duration dt {30.0, phy_const::tu_per_sec};
  auto sp = std::make_unique<eom::Adams4th>(std::move(deq),
                                            dt,
                                            jdStart,
                                            kep_oe.getCartesian());
  auto propagator = std::make_unique<eom::SpEphemeris>("sat",
                                                       jdStart,
                                                       jdStop,
                                                       f2i,
                                                       std::move(sp));

    // Recreate EOM to generate acceleration for Hermite interpolator
  forceModel = std::make_unique<eom::GravityStd>(12, 12);
  deq = std::make_unique<eom::Deq>(std::move(forceModel), f2i);
  sunGrav = std::make_unique<eom::ThirdBodyGravity>(
      phy_const::gm_sun,
      std::make_unique<eom::SunMeeus>(f2i)
  );
  deq->addForceModel(std::move(sunGrav));
  moonGrav = std::make_unique<eom::ThirdBodyGravity>(
      phy_const::gm_moon,
      std::make_unique<eom::MoonMeeus>(f2i)
  );
  deq->addForceModel(std::move(moonGrav));

    // Hermite poly duration
  eom::Duration poly_dur {poly_dur_minutes, phy_const::tu_per_min};
    // Move poly start at 1/10th poly duration
  auto dt_coarse = poly_dur*0.1;
    // Check poly error at 1/100th poly duration
  auto dt_fine = dt_coarse*1.0;
    // Max deviations in position and velocity magnitude
  double dp_max {0.0};
  double dv_max {0.0};

  jdStop += poly_dur*(-1.0);
  while (jdStart <= jdStop) {
      // Start and stop times
    auto jd1 = jdStart;
    auto jd2 = jd1 + poly_dur;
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
    eom::Hermite2<double, 3> hitp(poly_dur.getTu(),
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
      //std::cout << "\nTime:  " << dt_tu*phy_const::sec_per_tu << " sec";
      //std::cout << "\n       dp = " << phy_const::m_per_du*dp << " m";
      //std::cout << "\n       dv = "
      //          << phy_const::m_per_du*phy_const::tu_per_sec*dv << " m/s";
  
      jd += dt_fine;
    }
    jdStart += dt_coarse;
  }

  std::cout << "\nOrbit:" << kep_oe;
  std::cout << "\n\nUsing " << phy_const::min_per_tu*poly_dur.getTu()
            << " minute duration Hermite polynomial";
  std::cout << "\nMax position error is "
            << phy_const::m_per_du*dp_max << " meters";
  std::cout << "\nMax velocity error is "
            << phy_const::m_per_du*phy_const::tu_per_sec*dv_max << " meter/sec";
  
  std::cout << '\n';
}

