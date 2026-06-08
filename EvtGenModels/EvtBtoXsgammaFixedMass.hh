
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

#ifndef EVTBTOXSGAMMAFIXEDMASS_HH
#define EVTBTOXSGAMMAFIXEDMASS_HH

#include "EvtGenModels/EvtBtoXsgammaAbsModel.hh"

/**
 * @class EvtBtoXsgammaFixedMass
 * @brief A "delta-function" model that assigns a single, fixed hadronic mass to all events.
 * * @details This model is primarily used for systematic studies or detector resolution 
 * measurements. Unlike the Kagan-Neubert or Ali-Greub models, it does not simulate 
 * a physical mass spectrum; instead, it returns a constant mass value specified 
 * in the decay card.
 */
class EvtBtoXsgammaFixedMass : public EvtBtoXsgammaAbsModel {
  public:
    /**
     * @brief Initializes the fixed-mass model.
     * @details Accepts either 1 or 2 arguments from the decay card:
     * - **1 Argument:** Defaults the hadronic mass $m_H$ to 2.0 GeV.
     * - **2 Arguments:** Sets $m_H$ to the value provided in the second argument.
     *
     * @param nArg Number of arguments (expects 1 or 2).
     * @param args Array of parameters where `args[1]` is the desired fixed mass [GeV].
     */
    void init( int nArg, double* args ) override;

    /**
     * @brief Returns the fixed hadronic mass.
     * @param code Ignored in this implementation.
     * @return The constant value stored in m_mH [GeV].
     */
    double getMass( const int code ) const override;

  private:
    double m_mH;    ///< The fixed hadronic mass value [GeV].
};
#endif
