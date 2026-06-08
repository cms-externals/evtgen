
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

#ifndef EVTBTOXSGAMMAALIGREUB_HH
#define EVTBTOXSGAMMAALIGREUB_HH

#include "EvtGenModels/EvtBtoXsgammaAbsModel.hh"

/**
 * @class EvtBtoXsgammaAliGreub
 * @brief Implementation of the non-resonant @f$b \to s \gamma@f$ decay model based on Ali and Greub.
 *
 * @details This model provides a parameterized lineshape for the hadronic mass @f$m_{X_s}@f$ 
 * based on the theoretical calculations in:
 * [Ali and Greub, Phys. Lett. B 361, 146-154 (1995)](https://doi.org/10.1016/0370-2693(95)01118-A).
 * * The model uses fixed physics parameters:
 * - @f$m_B = 5.279@f$ GeV
 * - @f$m_t = 174.3@f$ GeV
 * - @f$m_s = 0.48@f$ GeV
 * - Spectator quark mass @f$m_q = 0.150@f$ GeV with Fermi momentum @f$p_F = 265@f$ MeV (CLEO fit).
 *
 * This class requires zero arguments in the decay card as all parameters are hardcoded 
 * via fits to the theoretical spectra.
 */
class EvtBtoXsgammaAliGreub : public EvtBtoXsgammaAbsModel {
  public:
    /**
     * @brief Initializes the model. 
     * @note Requires 0 arguments from the decay card.
     */
    void init( int nArg, double* args ) override;

    /**
     * @brief Samples the hadronic mass @f$m_{X_s}@f$ using an acceptance-rejection method.
     * @details The mass is sampled from a piecewise 18-parameter fit to the Ali-Greub 
     * theoretical spectrum. The fit consists of:
     * - Quadratic functions for the low-mass regions.
     * - A Gaussian for the peak region.
     * - A 5th-order polynomial for the high-mass tail.
     *
     * The spectrum is automatically adjusted based on the particle code:
     * - **@f$X_{su}, X_{sd}@f$**: Truncated at the @f$K \pi@f$ threshold (@f$\approx 0.6373@f$ GeV).
     * - **@f$X_{ss}@f$**: Truncated at the @f$KK@f$ threshold (@f$\approx 0.9964@f$ GeV).
     * @param Xscode The EvtGen particle ID used to determine @f$K\pi@f$ vs @f$KK@f$ thresholds.
     * @return The sampled hadronic mass [GeV] within the range @f$[min, 4.5]@f$.
     */
    double getMass( const int Xscode ) const override;
};

#endif
