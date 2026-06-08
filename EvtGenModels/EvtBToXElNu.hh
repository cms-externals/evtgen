
/***********************************************************************
* Copyright 1998-2021 CERN for the benefit of the EvtGen authors       *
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

#ifndef EvtBTOXELNU_HH
#define EvtBTOXELNU_HH

#include "EvtGenBase/EvtDecayAmp.hh"
#include "EvtGenBase/EvtSemiLeptonicAmp.hh"
#include "EvtGenBase/EvtSemiLeptonicFF.hh"

#include <memory>

class EvtParticle;

/**
 * @class EvtBToXElNu
 * @brief Universal model for semileptonic B decays to scalar, vector, or tensor mesons.
 *
 * @details This class serves as decay model for various semileptonic form factor (FF) 
 * models. It calculates the decay matrix element for @f$ B \to X \ell \nu @f$ 
 * transitions where @f$ X @f$ can be a scalar, vector, or tensor meson. 
 * The specific physics model (BCL, BGL, etc.) is chosen via the first 
 * argument in the decay card.
 *
 * ### Form Factor Selection
 * The first parameter in the argument list defines the FF model. Subsequent 
 * parameters are passed directly to that model's constructor. The required 
 * number of parameters depends on both the chosen model and the spin of the 
 * daughter meson @f$ X @f$.
 *
 * | Model Name | Supported States | Parameter Requirements | Documentation Link |
 * | :--- | :--- | :--- | :--- |
 * | **BCL** | Scalar, Vector | Scalar: 8 params; Vector: 11 params | @ref EvtBCLFF |
 * | **BGL** | Scalar, Vector | Scalar: 8 params; Vector: 6 params | @ref EvtBGLFF |
 * | **LLSW** | Scalar, Vector, Tensor | Scalar (Broad): 3 params; Vector/Tensor (Narrow): 4 params | @ref EvtLLSWFF |
 * | **HQET3** | Scalar, Vector | Scalar: 3 params; Vector: 5 params | @ref EvtHQET3FF |
 *
 * @note The specific meaning of the numerical parameters depends on the 
 * underlying FF model. Click the class names above to see the specific constructor 
 * signatures and parameter definitions for each FF model.
 *
 * ### Example Decay Cards
 * @code
 * # Example 1: B -> pi/rho using BCL (Bourrely-Caprini-Lellouch)
 * Decay B-
 * 0.50 pi0  e-  anti-nu_e BTOXELNU BCL 0.419 -0.495 -0.43 0.22 0.510 -1.700 1.53 4.52;
 * 0.50 rho0 e-  anti-nu_e BTOXELNU BCL -0.86 1.43 0.26 0.38 0.16 0.29 0.72 0.37 0.33 -0.87 1.88;
 * Enddecay
 *
 * # Example 2: B -> D(*) using BGL (Boyd-Grinstein-Lebed)
 * Decay B-
 * 0.50 D*0  e-  anti-nu_e BTOXELNU BGL 0.02596 -0.06049 0.01311 0.01713 0.00753 -0.09346;
 * 0.50 D0   e-  anti-nu_e BTOXELNU BGL 0.0126 -0.094 0.34 -0.1 0.0115 -0.057 0.12 0.4;
 * Enddecay
 *
 * # Example 3: B -> D** using LLSW (Leibovich-Ligeti-Stewart-Wise)
 * Decay B-
 * 0.50 D_0*0 e-  anti-nu_e BTOXELNU LLSW 0.68 -0.2 0.3;
 * 0.50 D_2*0 e-  anti-nu_e BTOXELNU LLSW 0.71 -1.6 -0.5 2.9;
 * Enddecay
 *
 * # Example 4: B -> D(*) using CLN/HQET3 (Heavy Quark Effective Theory)
 * Decay B0
 * 0.50 D*-  tau+  nu_tau BTOXELNU HQET3 0.912 1.205 1.15 1.404 0.854;
 * 0.50 D-   tau+  nu_tau BTOXELNU HQET3 1.0541 1.128 1.0;
 * Enddecay
 * @endcode
 */
class EvtBToXElNu : public EvtDecayAmp {
  public:
    /** Default constructor */
    EvtBToXElNu() = default;

    /** Returns name of module */
    std::string getName() const override;

    /** Clones module */
    EvtDecayBase* clone() const override;

    /** Creates a decay */
    void decay( EvtParticle* p ) override;

    /** Sets maximal probab. */
    void initProbMax() override;

    /** Initializes module */
    void init() override;

  private:
    /** Pointers needed for FFs */
    std::unique_ptr<EvtSemiLeptonicFF> m_ffmodel{ nullptr };

    /** Pointers needed to calculate amplitude */
    std::unique_ptr<EvtSemiLeptonicAmp> m_calcamp{ nullptr };
};
#endif
