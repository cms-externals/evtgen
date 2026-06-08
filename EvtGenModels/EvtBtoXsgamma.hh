
/***********************************************************************
* Copyright 1998-2020 CERN for the benefit of the EvtGen authors       *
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

#ifndef EVTBTOXSGAMMA_HH
#define EVTBTOXSGAMMA_HH

#include "EvtGenBase/EvtDecayIncoherent.hh"

#include "EvtGenModels/EvtBtoXsgammaAbsModel.hh"

#include <memory>

class EvtParticle;

/**
 * @class EvtBtoXsgamma
 * @brief Main decay model for non-resonant @f$B \to X_s \gamma@f$ decays.
 *
 * @details This class acts as a factory that dispatches the hadronic mass generation 
 * to a specific theoretical or systematic model based on the first argument 
 * provided in the decay card. 
 * * ### Available Models
 * | ID | Class | Model Description | Additional Args |
 * | :--- | :--- | :--- | :--- |
 * | **1** | @ref EvtBtoXsgammaAliGreub | Ali-Greub (1995) parameterized fits | 0 |
 * | **2** | @ref EvtBtoXsgammaKagan | Kagan-Neubert (1999) NLO calculation | 0, 10, or 12 |
 * | **3** | @ref EvtBtoXsgammaFixedMass | Constant @f$m_H@f$ value (Systematics) | 0 or 1 |
 * | **4** | @ref EvtBtoXsgammaFlatEnergy | Flat photon energy spectrum (Toys) | 0 or 2 |
 *
 * ### Example Usage
 * @code
 * # Use Ali-Greub model (Model 1)
 * Decay B0
 * 1.000  Xsd  gamma  BTOXSGAMMA 1;
 * Enddecay
 *
 * # Use Kagan-Neubert (Model 2) with full default parameters
 * Decay B0
 * 1.000  Xsd  gamma  BTOXSGAMMA 2 2 5.279 4.80 4.8 -0.3 0.9 0.084 100 80 1.1 4.5;
 * Enddecay
 *
 * # Use Fixed-Mass (Model 3) with default 2.0 GeV
 * Decay B0
 * 1.000  Xsd  gamma  BTOXSGAMMA 3;
 * Enddecay
 *
 * # Use Flat photon energy (Model 4) in default range between 1.7 GeV 
 * # and the kinematically allowed maximum.
 * Decay B0
 * 1.000  Xsd  gamma  BTOXSGAMMA 4;
 * Enddecay
 * @endcode
 */
class EvtBtoXsgamma : public EvtDecayIncoherent {
  public:
    /** @brief Returns the model name "BTOXSGAMMA". */
    std::string getName() const override;

    /** @brief Creates a new instance of the BTOXSGAMMA model. */
    EvtDecayBase* clone() const override;

    /** @brief Sets the maximum probability for the rejection sampling. */
    void initProbMax() override;

    /**
     * @brief Initialises the model and selects the underlying mass model.
     * @details Reads the first argument to instantiate the correct @ref EvtBtoXsgammaAbsModel
     * and passes the remaining arguments to that model's initialization.
     */
    void init() override;

    /**
     * @brief Executes the decay simulation.
     * @details Generates the @f$X_s@f$ mass using the selected model and performs 
     * two-body phase space decay in the @f$B@f$ rest frame.
     */
    void decay( EvtParticle* p ) override;

  private:
    /** @brief Smart pointer to the selected physics model implementation. */
    std::unique_ptr<EvtBtoXsgammaAbsModel> m_model;
};
#endif
