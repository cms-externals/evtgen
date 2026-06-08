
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

#ifndef EVTPHSP_HH
#define EVTPHSP_HH

/// @addtogroup EvtGenModels
/// @{

#include "EvtGenBase/EvtDecayIncoherent.hh"

class EvtParticle;

/**
 * @class EvtPhsp
 * @brief Decay model for generic flat phase-space decays to N daughters.
 *
 * @details Registered model name: **PHSP**
 *
 * Distributes the decay products of any particle uniformly over the
 * available N-body phase space. All spins in both the initial and final
 * states are averaged: no spin correlations or angular distributions are
 * applied. The model accepts any number of daughters and requires no
 * additional arguments in the decay file.
 *
 * ### Decay file usage
 * @code
 * Decay <mother>
 *   <BR>  D1 D2 ... DN   PHSP;
 * Enddecay
 * @endcode
 *
 * ### Example
 * Four-body phase-space decay \f$D^0 \to K^{*-} \pi^+ \pi^0 \pi^0\f$:
 * @code
 * Decay D0
 *   1.000  K*-  pi+  pi0  pi0   PHSP;
 * Enddecay
 * @endcode
 */
class EvtPhsp : public EvtDecayIncoherent {
  public:
    /**
     * Return the model name string @c "PHSP".
     */
    std::string getName() const override;

    /**
     * Create and return a clone of this model instance.
     */
    EvtDecayBase* clone() const override;

    /**
     * Initialise the model.
     *
     * Verifies that no arguments are provided in the decay file entry
     * (PHSP takes none). Reports an error and aborts if any arguments
     * are found.
     */
    void init() override;

    /**
     * Disable the probability maximum.
     *
     * Phase space is flat by definition, so no accept/reject maximum
     * is needed. Calls @c noProbMax() to suppress the normalisation step.
     */
    void initProbMax() override;

    /**
     * Generate the N-body phase-space decay of particle @p p.
     *
     * Populates the four-momenta of all daughters by delegating to
     * EvtParticle::initializePhaseSpace(), which distributes events
     * uniformly over phase space with unit weight.
     *
     * @param p  The decaying particle whose daughters will be filled.
     */
    void decay( EvtParticle* p ) override;
};

/// @}
#endif
