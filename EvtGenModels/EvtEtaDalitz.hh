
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

#ifndef EVTETADALITZ_HH
#define EVTETADALITZ_HH

#include "EvtGenBase/EvtDecayAmp.hh"

class EvtParticle;

/**
 * @class EvtEtaDalitzAbs
 * @brief Abstract base class for eta and eta' Dalitz decays into three-body final states.
 *
 * @details This class provides the common physics framework for calculating 
 * Dalitz plot densities using various parameterizations. It is not intended 
 * to be used directly in a decay card; instead, use one of the concrete 
 * "shell" classes (e.g., EvtEtaPi0Dalitz).
 *
 * The model selection is handled internally based on the class name. 
 * Supported modes include:
 * - **STANDARD**: @f$ \eta \to \pi^+ \pi^- \pi^0 @f$ (Layter et al.)
 * - **PI0**: @f$ \eta/\eta' \to 3\pi^0 @f$ (KLOE slope @f$ \alpha @f$)
 * - **ETAPRIME**: @f$ \eta' \to \pi \pi \eta @f$ (4-parameter expansion)
 * - **FULL**: General expansion (6-parameter expansion)
 */
class EvtEtaDalitzAbs : public EvtDecayAmp {
  public:
    std::string getName() const override = 0;

    EvtDecayBase* clone() const override = 0;

    /** Checks that the number of input parameters are correct
     * depending on Mode.
     *  - 3 scalar particles (check on spin). 
     *  - Require last child to be electrically neutral.
     *  - Initialise maximum probability value depending on Mode.
     */
    void init() override;

    /** Sets the Maximum probability for the PHSP reweight.
     *  Maximum value is inherited from the EvtEtaDalitz class.
     */
    void initProbMax() override;

    /** Function that implements the energy-dependent Dalitz decay.*/
    void decay( EvtParticle* p ) override;

  private:
    /**
     * @brief Supported Dalitz plot expansion modes.
     * * Defines the specific matrix element calculation and the required 
     * number of parameters to be parsed from the decay card.
     */
    enum class Mode
    {
        STANDARD,    ///< Standard eta -> pi+ pi- pi0 (0 args)
        PI0,         ///< Neutral eta -> 3pi0 (1 arg: alpha)
        ETAPRIME,    ///< Eta' -> eta pi pi (4 args: a, b, c, d)
        FULL         ///< Full polynomial expansion (6 args: a, b, c, d, e, f)
    };

    /** @brief Currently active decay mode, determined by the model name in the decay card. */
    Mode m_mode;

    /**
     * @brief Internal storage for Dalitz plot slope and shape parameters.
     * @details This vector is resized and populated during init(). If no arguments 
     * are provided in the decay card, it is filled with default values 
     * corresponding to the active #m_mode.
     */
    std::vector<double> m_params;
};

/**
 * @brief Model for @f$ \eta \to \pi^+ \pi^- \pi^0 @f$ (ETA_DALITZ).
 * @details Based on the amplitude parameterization from Layter et al. 
 * [PRD 7 2565 (1973)](https://doi.org/10.1103/PhysRevD.7.2565). 
 * Requires 0 arguments.
 * @f[ |M|^2 = 1 - 1.07 \cdot Y @f]
 * where the kinematic variable @f$ Y @f$ is a function of the pion kinetic energies in the 
 * mother rest frame.
 * ### Example
 * @code
 * Decay eta
 * 1.00 pi+ pi- pi0 ETA_DALITZ;
 * Enddecay
 * @endcode
 */
class EvtEtaDalitz : public EvtEtaDalitzAbs {
  public:
    std::string getName() const override { return "ETA_DALITZ"; }
    EvtDecayBase* clone() const override { return new EvtEtaDalitz; }
};

/**
 * @brief Model for @f$ \eta/\eta' \to 3\pi^0 @f$ (ETA_PI0DALITZ).
 * @details Based on the KLOE collaboration, [Phys.Lett. B694 (2011) 16-21](https://doi.org/10.1016/j.physletb.2010.09.022). 
 * Requires 1 or no argument.
 * @f[ |M|^2 = 1 + 2 \alpha z @f]
 * where @f$ z @f$ is the radial distance from the center of the Dalitz plot.
 * @f[z = \frac{2}{3} \sum_{i=1}^{3} \left( \frac{3E_i - M}{M - \sum m_j} \right)^2@f]
 * Note: The class handles non-physical values by shrinking the phase space, 
 * accommodating the PDG value for @f$\eta' \to 3\pi^0@f$ (@f$\alpha = -0.61 \pm 0.07@f$).
 * @param alpha The slope coefficient. The default value if no argument is provided is -0.0135. 
 * ### Example
 * @code
 * Decay eta
 * 1.00 pi0 pi0 pi0 ETA_PI0DALITZ  -0.0135;
 * EndDecay 
 * @endcode
 */
class EvtEtaPi0Dalitz : public EvtEtaDalitzAbs {
  public:
    std::string getName() const override { return "ETA_PI0DALITZ"; }
    EvtDecayBase* clone() const override { return new EvtEtaPi0Dalitz; }
};

/**
 * @brief Model for @f$ \eta' \to \pi \pi \eta @f$ (ETAPRIME_DALITZ).
 * @details Uses a 4-parameter power expansion for the amplitude. 
 * Requires 4 or no arguments. Based on the 
 * ([PDG 2015](https://doi.org/10.1088/1674-1137/38/9/090001)), 
 * @f[ |M|^2 = 1 + aY + bY^2 + cX + dX^2 @f]
 * where @f$ X @f$ and @f$ Y @f$ are linear combinations of the kinetic energies in the @f$ eta' @f$ rest frame.
 * @note Particle order: The last daughter should be the @f$ \eta @f$ or @f$ \pi^0 @f$.
 * @param a,b,c,d Expansion coefficients (@f$ c \neq 0 @f$ implies CPV). 
 * If no arguments are provided, the default values are 
 * (a, b, c, d) = ( -0.047, -0.069, 0.0, 0.073 )
 * ### Example
 * From BESIII [PRD 92 (2015) 012014](https://doi.org/10.1103/PhysRevD.92.012014).
 * @code
 * Decay eta'
 * 1.0 pi+ pi- eta ETAPRIME_DALITZ -0.047 -0.069 0.0 0.073;
 * EndDecay
 * @endcode
 */
class EvtEtaPrimeDalitz : public EvtEtaDalitzAbs {
  public:
    std::string getName() const override { return "ETAPRIME_DALITZ"; }
    EvtDecayBase* clone() const override { return new EvtEtaPrimeDalitz; }
};

/**
 * @brief Extended model for general @f$ \eta/\eta' @f$ decays (ETA_FULLDALITZ).
 * @details Uses a 6-parameter power expansion for the amplitude. Requires 6 or no arguments.
 * Based on the
 * ([PDG 2015](https://doi.org/10.1088/1674-1137/38/9/090001)), 
 * @f[ |M|^2 = 1 + aY + bY^2 + cX + dX^2 + eXY + fY^3 @f]
 * where @f$ X @f$ and @f$ Y @f$ are linear combinations of the kinetic energies in the @f$ eta^{(')} @f$ rest frame.
 * @param a,b,c,d,e,f Expansion coefficients (@f$ c, e \neq 0 @f$ imply CPV).
 * If no arguments are provided, the default values are 
 * (a, b, c, d, e, f) = ( -1.128, 0.153, 0.0, 0.085,  0.0, 0.173 )
 * ### Example
 * From BESIII [PRD 92 (2015) 012014](https://doi.org/10.1103/PhysRevD.92.012014).
 * @code
 * Decay eta
 * 1.00 pi+ pi- pi0 ETA_FULLDALITZ -1.128 0.153 0.0 0.085 0.0 0.173;
 * EndDecay`
 * @endcode
 */
class EvtEtaFullDalitz : public EvtEtaDalitzAbs {
  public:
    std::string getName() const override { return "ETA_FULLDALITZ"; }
    EvtDecayBase* clone() const override { return new EvtEtaFullDalitz; }
};

#endif
