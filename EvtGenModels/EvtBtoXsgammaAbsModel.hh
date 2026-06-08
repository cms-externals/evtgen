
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

#ifndef EVTBTOXSGAMMAABSMODEL_HH
#define EVTBTOXSGAMMAABSMODEL_HH

/**
 * @class EvtBtoXsgammaAbsModel
 * @brief Base class for all @f$B \to X_s \gamma@f$ hadronic mass models.
 *
 * @details This abstract interface defines the requirements for any model used to 
 * generate the @f$X_s@f$ system kinematics. Subclasses must implement the logic to 
 * return a hadronic mass ($m_H$) either by sampling a theoretical distribution 
 * (like Kagan-Neubert or Ali-Greub) or by returning a fixed value.
 */
class EvtBtoXsgammaAbsModel {
  public:
    /** @brief Virtual destructor to ensure proper cleanup of derived models. */
    virtual ~EvtBtoXsgammaAbsModel() = default;

    /**
     * @brief Initialization interface for model-specific parameters.
     * @details This method is called during the model setup phase. Derived classes 
     * use this to parse parameters from the decay card and perform 
     * any necessary pre-calculations (e.g., populating look-up tables).
     * @param nArg Number of arguments provided in the decay card.
     * @param args Array of double-precision parameters from the decay card.
     */
    virtual void init( int nArg, double* args );

    /**
     * @brief Pure virtual interface to retrieve the hadronic mass @f$m_H@f$.
     * @details This is called for every event generation. The implementation 
     * should return a mass value that will be used to construct the @f$X_s@f$ 
     * particle's four-momentum.
     * @param code The EvtGen particle ID (PDG-like) of the @f$X_s@f$ candidate.
     * @return The hadronic mass for the current event in GeV.
     */
    virtual double getMass( const int code ) const = 0;
};
#endif
