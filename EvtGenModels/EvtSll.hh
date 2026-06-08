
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

#ifndef EVTSLL_HH
#define EVTSLL_HH

#include "EvtGenBase/EvtDecayAmp.hh"

class EvtParticle;

/**
 * @class EvtSll
 * @brief Decay model to handle decays of the form: SCALAR -> DIRAC DIRAC
 * @details Registered model name: @c SLL
 *
 * No additional arguments are required in the decay file.
 *
 * Handles lepton-flavour-conserving decays such as @f$ B^0 \to \mu^- \mu^+ @f$
 * as well as lepton-flavour-violating decays such as @f$ B^0 \to \tau^- \mu^+ @f$.
 *
 * ### Physics description
 *
 * This model implements a pure @f$ V-A @f$ leptonic current.
 * The amplitude is calculated as @f$ \mathcal{A} = \langle \ell \bar{\ell} | J^\mu | 0 \rangle p_\mu @f$,
 * where @f$ J^\mu @f$ is the @f$ V-A @f$ current @f$ \bar{u}(p_1)\gamma^\mu(1-\gamma^5)v(p_2) @f$.
 *
 * For anti-particles, CP symmetry is enforced by taking the complex conjugate of the transition amplitude.
 *
 * ### Decay file usage
 * @code
 * Decay <Parent>
 *   <BF> <L1> <L2> SLL
 * Enddecay
 * @endcode
 *
 * ### Example
 * LFV decay @f$ B^0 \to \tau^- \mu^+ @f$:
 * @code
 * Decay B0
 *   1.0 tau- mu+ SLL
 * Enddecay
 * @endcode
 *
 * @anchor sll-ordering
 * @note **Children reordering**:
 * To ensure consistent helicity definitions, children are automatically reordered during @c init().
 * The children will be reordered according to the following rules:
 * - If lepton flavours are the same, e.g. @f$ \mu^+ \mu^- @f$, the PDG code signs are used:
 *   - +ve -> +ve -ve
 *   - -ve -> -ve +ve
 * - If lepton flavours are different, e.g. @f$ \tau^+ \mu^- @f$, the more massive lepton is placed first:
 *   - X -> heavier lighter
 */

class EvtSll : public EvtDecayAmp {
  public:
    /**
     * @copybrief EvtDecayBase::getName()
     * @return The model name string @c SLL
     */
    std::string getName() const override;

    /// @copydoc EvtDecayBase::clone()
    EvtDecayBase* clone() const override;

    /**
     * @copybrief EvtDecayBase::init()
     * @details Performs the following checks/actions:
     * - Checks that no arguments are provided in the decay file
     * - Checks that there are two daughters specified in the decay file
     * - Checks that the types of parent and daughters are SCALAR -> DIRAC DIRAC
     * - Enforces ordering of the children using @c reorderDaugs() to match the @ref sll-ordering "ordering rules" for this model
     */
    void init() override;

    /**
     * @copybrief EvtDecayBase::initProbMax()
     * @details Calls @c setProbMax() with specific values depending on the decay mode
     */
    void initProbMax() override;

    /**
     * @copydoc EvtDecayBase::decay()
     * @details Initialises the four-momentum of the decay products,
     * by delegating to @c EvtParticle::initializePhaseSpace(),
     * then calculates the amplitudes for the different spin states using
     * @c EvtLeptonVACurrent().
     */
    void decay( EvtParticle* p ) override;
};

#endif
