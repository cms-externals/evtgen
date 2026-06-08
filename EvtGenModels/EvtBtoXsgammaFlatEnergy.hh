
/***********************************************************************
* Copyright 1998-2026 CERN for the benefit of the EvtGen authors       *
*                                                                      *
* This file is part of EvtGen.                                         *
*                                                                      *
* EvtGen is free software: you can redistribute it and/or modify       *
* it under the terms of the GNU General Public License as published by *
* the Free Software Foundation, either version 3 of the License, or    *
* (at your option) any later version.                                  *
*                                                                      *
* EvtGen is distributed in the hope that it will be useful,            *
* but WITHOUT ANY WARRANTY; without even the implied warranty of       *
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        *
* GNU General Public License for more details.                         *
*                                                                      *
* You should have received a copy of the GNU General Public License    *
* along with EvtGen.  If not, see <https://www.gnu.org/licenses/>.     *
***********************************************************************/

#ifndef EVTBTOXSGAMMAFLATENERGY_HH
#define EVTBTOXSGAMMAFLATENERGY_HH

#include "EvtGenModels/EvtBtoXsgammaAbsModel.hh"

/**
 * @class EvtBtoXsgammaFlatEnergy
 * @brief A toy model that generates a uniform (flat) photon energy spectrum.
 *
 * @details This model samples the photon energy @f$E_\gamma@f$ uniformly between
 * a specified minimum and maximum range. The hadronic mass @f$m_H@f$ is then
 * derived from the kinematics of a two-body @f$B \to X_s \gamma@f$ decay:
 * @f$m_H = \sqrt{m_B^2 - 2 m_B E_\gamma}@f$.
 *
 * This is primarily used for acceptance studies and efficiency corrections
 * across the photon energy range, rather than for physical event simulation.
 */
class EvtBtoXsgammaFlatEnergy : public EvtBtoXsgammaAbsModel {
  public:
    /**
     * @brief Initializes the flat-energy model.
     * @details Accepts either 1 or 3 arguments:
     * - **1 Argument:** Defaults @f$E_{\gamma,min}@f$ to 1.7 GeV and @f$E_{\gamma,max}@f$ to the
     * kinematic limit (just above the @f$K\pi@f$ threshold).
     * - **3 Arguments:** Sets @f$E_{\gamma,min}@f$ and @f$E_{\gamma,max}@f$ to user values.
     * * The function validates that @f$E_{max}@f$ does not exceed the physical kinematic
     * limit @f$E_{limit} = \frac{m_B^2 - (m_\pi + m_K)^2}{2 m_B}@f$.
     * * @param nArg Number of arguments (expects 1 or 3).
     * @param args Array where `args[1]` is @f$E_{min}@f$ and `args[2]` is @f$E_{max}@f$ [GeV].
     */
    void init( int nArg, double* args ) override;

    /**
     * @brief Samples a hadronic mass based on a flat photon energy distribution.
     * @details First samples @f$E_\gamma \sim \mathrm{Uniform}(E_{min}, E_{max})@f$, then
     * calculates and returns the corresponding @f$m_H@f$.
     * @param code Ignored.
     * @return The sampled hadronic mass [GeV].
     */
    double getMass( const int code ) const override;

  private:
    double m_eMin;    ///< Minimum photon energy [GeV]
    double m_eMax;    ///< Maximum photon energy [GeV]
    double m_mB0;     ///< B meson mass used for kinematic conversion [GeV]
    double m_eRange;    ///< Pre-calculated range ($E_{max} - E_{min}$) for random sampling
};
#endif
