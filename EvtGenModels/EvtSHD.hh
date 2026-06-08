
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

#ifndef EVTSHD_HH
#define EVTSHD_HH

#include "EvtGenBase/EvtAmp.hh"
#include "EvtGenBase/EvtDecayAmp.hh"

#include <string>

class EvtParticle;

/**
 * @class EvtSHD
 * @brief Semileptonic hyperon decay model:
 * @f$ B_1(1/2^+) \to B_2(1/2^+) \ell \bar{\nu}_\ell @f$.
 *
 * This model implements the amplitude-based calculation for semileptonic baryon decays,
 * allowing EvtGen to correctly propagate spin-density information throughout the decay chain.
 *
 * ### Physics Context
 * - **Lambda0 decays:** By default,
 * @f$ \Lambda^0 \to p^+ \ell^- \bar{\nu}_\ell @f$ (and its CP conjugate)
 * uses six Weinberg-basis Form Factors (@f$ F_1, F_2, F_3, G_1, G_2, G_3 @f$) derived from LQCD.
 * Reference: Bacchio & Konstantinou
 * DOI: [Phys. Rev. Lett. 135 (2025) 231901](https://doi.org/10.1103/bvs9-wcsj),
 * arXiv: [arXiv:2507.09970](https://arxiv.org/abs/2507.09970)
 * - **Legacy modes:** 
 * Other hyperon channels (@f$ \Sigma, \Xi @f$) use constant ratios @f$ g_1/f_1 @f$ and @f$ f_2/f_1 @f$.
 * Reference: Chang, Gonzalez-Alonso & Martin Camalich, PRL 114 (2015) 161802
 * DOI: [Phys. Rev. Lett. 114 (2015) 161802](https://doi.org/10.1103/PhysRevLett.114.161802),
 * arXiv: [arXiv:1412.8484](https://arxiv.org/abs/1412.8484)
 *
 * ### Decay File Usage
 * **Model Name:** `SHD`
 *
 * **Arguments:**
 * - **None:** Automatic selection (LQCD for @f$ \Lambda \to p @f$, legacy constants for others).
 * - **Two arguments:** Manually force the legacy ratios:
 * - `Arg0`: The value for @f$ g_1 / f_1 @f$.
 * - `Arg1`: The value for @f$ f_2 / f_1 @f$.
 *
 * @code
 * # Example: Manual legacy setup
 * Decay Xi-
 * 1.0  Lambda0 e- anti-nu_e  SHD 0.25 0.085;
 * Enddecay
 * @endcode
 */
class EvtSHD : public EvtDecayAmp {
  public:
    /**
     * @copybrief EvtDecayBase::getName()
     * @return The model name string @c SHD.
     */
    std::string getName() const override { return "SHD"; }

    /// @copydoc EvtDecayBase::clone()
    EvtDecayBase* clone() const override { return new EvtSHD( *this ); }

    /**
     * @copybrief EvtDecayBase::init()
     * @details Checks that the decay is 1/2+ to 1/2+ and configures the
     * Form Factor source based on user arguments or particle IDs.
     */
    void init() override;

    /**
     * @copybrief EvtDecayBase::initProbMax()
     * @details Scans the @f$ q^2 @f$ and angular phase space. This implementation
     * accounts for parent polarization by calculating the maximum eigenvalue
     * of the spin density matrix.
     */
    void initProbMax() override;

    /**
     * @copybrief EvtDecayBase::decay(EvtParticle*)
     * @details Delegated to @c calcAmp to populate the @c EvtAmp vertex.
     * @param p The decaying parent particle.
     */
    void decay( EvtParticle* p ) override;

  private:
    /** @brief Source selection for form factor calculations. */
    enum class FormFactorSource
    {
        Legacy,    ///< Constant ratios g1/f1, f2/f1
        LQCD       ///< z-expansion coefficients from Lattice QCD
    };

    /** @brief Internal container for the six Weinberg-basis form factors. */
    struct FormFactors {
        double f1;           ///< Vector
        double f2;           ///< Weak Magnetism
        double f3;           ///< Induced Scalar
        double g1;           ///< Axial-Vector
        double g2;           ///< Induced Pseudo-Tensor
        double g3;           ///< Induced Pseudoscalar
        double massScale;    ///< Mass scale used in the tensor couplings
    };

    /// Selected form-factor source
    FormFactorSource m_ffSource{ FormFactorSource::Legacy };
    /// Legacy constant ratio @f$ g_1/f_1 @f$, set during init()
    double m_g1f1{ 0.0 };
    /// Legacy constant ratio @f$ f_2/f_1 @f$, set during init()
    double m_f2f1{ 0.0 };

    /**
     * @brief Calculates form factors for a given @f$ q^2 @f$.
     * @param baryon The daughter baryon.
     * @param q2 The squared momentum transfer.
     * @return A @c FormFactors struct containing all calculated values.
     */
    FormFactors formFactors( const EvtParticle& baryon, const double q2 ) const;

    /**
     * @brief Core amplitude calculation logic.
     * @details Contractions of the hadronic and leptonic currents.
     * This method is called by both @c decay() and @c initProbMax().
     * @param parent The parent particle.
     * @param amp The amplitude object to populate.
     */
    void calcAmp( const EvtParticle& parent, EvtAmp& amp ) const;
};

#endif
