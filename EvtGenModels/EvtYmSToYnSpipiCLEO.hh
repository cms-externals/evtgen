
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

#ifndef EVTYMSTOYNSPIPICLEO_HH
#define EVTYMSTOYNSPIPICLEO_HH

#include "EvtGenBase/EvtDecayAmp.hh"

class EvtParticle;

/**
 * @class EvtYmSToYnSpipiCLEO
 * @brief Model for \f$ \Upsilon(mS) \to \Upsilon(nS) \pi \pi \f$ decays using the CLEO matrix element formalism.
 *
 * @details This model describes the dipion invariant-mass \f$ m(\pi\pi) \f$ and 
 * helicity-angle distributions in the transitions between lower-lying \f$ \Upsilon \f$ 
 * states (\f$ n < m < 4 \f$). It was originally implemented in BaBar to reproduce 
 * the non-trivial \f$ m(\pi\pi) \f$ spectra observed by CLEO.
 *
 * For model details and experimental fits, see:
 * - CLEO Collaboration, [Phys.Rev.D 76 (2007) 072001](https://doi.org/10.1103/PhysRevD.76.072001)
 * - [arXiv:0705.3708 [hep-ex]](https://arxiv.org/abs/0705.3708)
 *
 * ### Physics Model
 * The matrix element is parameterized using the coefficients \f$ A \f$ and \f$ B \f$. 
 * This class requires the ratio \f$ B/A \f$ as input. The decay is generated in two steps:
 * 1. The decay \f$ \Upsilon(mS) \to X \Upsilon(nS) \f$ is generated in the parent rest frame.
 * 2. The intermediate state \f$ X \f$ subsequently decays via \f$ X \to \pi \pi \f$.
 *
 * The resulting four-momenta are consistently boosted to ensure all kinematic 
 * quantities are defined in the \f$ \Upsilon(mS) \f$ rest frame.
 *
 * ### Decay Card Arguments
 * The model requires exactly two real parameters corresponding to the complex ratio \f$ B/A \f$.
 *
 * | Index | Parameter | Description |
 * | :---: | :--- | :--- |
 * | 1 | \f$ \Re(B/A) \f$ | Real part of the ratio of matrix-element coefficients |
 * | 2 | \f$ \Im(B/A) \f$ | Imaginary part of the ratio of matrix-element coefficients |
 *
 * ### Example Usage
 * @code
 * # Transition: Upsilon(3S) -> Upsilon(1S) pi+ pi-
 * Decay Upsilon(3S)
 * 1.000  Upsilon     pi+  pi-  YMSTOYNSPIPICLEO -2.523 1.189;
 * Enddecay
 *
 * # Transition: Upsilon(3S) -> Upsilon(2S) pi+ pi-
 * Decay Upsilon(3S)
 * 1.000  Upsilon(2S) pi+  pi-  YMSTOYNSPIPICLEO -0.395 0.001;
 * Enddecay
 *
 * # Transition: Upsilon(2S) -> Upsilon(1S) pi+ pi-
 * Decay Upsilon(2S)
 * 1.000  Upsilon     pi+  pi-  YMSTOYNSPIPICLEO -0.753 0.000;
 * Enddecay
 * @endcode
 */
class EvtYmSToYnSpipiCLEO : public EvtDecayAmp {
  public:
    std::string getName() const override;
    EvtDecayBase* clone() const override;

    void decay( EvtParticle* p ) override;
    void init() override;
    void initProbMax() override;

  private:
    double m_ReB_over_A;
    double m_ImB_over_A;
};

#endif
