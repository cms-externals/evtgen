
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

#ifndef EVTSVS_HH
#define EVTSVS_HH

/// @addtogroup EvtGenModels
/// @{

#include "EvtGenBase/EvtDecayAmp.hh"

class EvtParticle;

/**
 * @class EvtSVS
 * @brief Decay model for scalar → vector + scalar transitions.
 *
 * @details Registered model name: **SVS**
 *
 * Handles the two-body decay of a scalar (S) parent into a vector
 * meson (V) and a scalar (S), properly computing the helicity amplitudes
 * for all three polarisation states of the vector daughter.
 *
 * By angular-momentum conservation only the longitudinal polarisation
 * (\f$\lambda=0\f$) of the vector can contribute; the transverse amplitudes
 * vanish automatically through the polarisation-sum algebra.
 * The decay amplitude is proportional to
 * \f[
 *   \mathcal{A}_\lambda = \hat{p}_{\mathrm{parent}} \cdot \varepsilon^*_\lambda(V),
 * \f]
 * where \f$\hat{p}_{\mathrm{parent}}\f$ is the normalised sum of the two
 * daughter four-momenta and \f$\varepsilon_\lambda\f$ are the polarisation
 * four-vectors of the vector meson. The probability maximum is set to 1.
 *
 * ### Decay file usage
 * The first daughter must be the vector meson; no arguments are required.
 * @code
 * Decay <scalar-mother>
 *   <BR>  V  S   SVS;
 * Enddecay
 * @endcode
 *
 * ### Example
 * \f$B^0 \to D^{*+} \pi^-\f$:
 * @code
 * Decay B0
 *   1.000  D*+  pi-   SVS;
 * Enddecay
 * @endcode
 *
 * @see EvtSVSCP for the CP-violating time-dependent extension of this model.
 */
class EvtSVS : public EvtDecayAmp {
  public:
    /**
     * Return the model name string @c "SVS".
     */
    std::string getName() const override;

    /**
     * Create and return a clone of this model instance.
     */
    EvtDecayBase* clone() const override;

    /**
     * Initialise and validate the decay descriptor.
     *
     * Checks that:
     * - no arguments are provided,
     * - exactly two daughters are declared,
     * - the parent has spin type SCALAR,
     * - daughter 0 has spin type VECTOR,
     * - daughter 1 has spin type SCALAR.
     */
    void init() override;

    /**
     * Set the maximum decay probability to 1.
     */
    void initProbMax() override;

    /**
     * Compute helicity amplitudes for the decay of particle @p p.
     *
     * Generates the phase-space configuration and evaluates the amplitude
     * \f$\mathcal{A}_\lambda = \hat{p}_{\mathrm{parent}} \cdot \varepsilon^*_\lambda(V)\f$
     * for each of the three vector-meson polarisations \f$\lambda = 0, 1, 2\f$.
     * The normalisation factor \f$m_V / (|\mathbf{p}_V| M_{\mathrm{parent}})\f$
     * is applied to the parent four-momentum before the contraction so that
     * the probability maximum equals 1.
     *
     * @param p  The decaying scalar particle.
     */
    void decay( EvtParticle* p ) override;
};

/// @}
#endif
