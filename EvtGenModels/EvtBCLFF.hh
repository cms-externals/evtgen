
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

#ifndef EVTBCLFF_HH
#define EVTBCLFF_HH

#include "EvtGenBase/EvtSemiLeptonicFF.hh"

#include <array>

/**
 * @class EvtBCLFF
 * @brief Form factor model based on the BCL (Bourrely-Caprini-Lellouch) z-expansion.
 *
 * @details This class implements the model-independent z-series expansion for 
 * semileptonic form factors. It maps the physical momentum transfer squared @f$q^2@f$ 
 * to a complex variable @f$z@f$, allowing for a rapidly converging power series.
 *
 * Reference:
 * - Bourrely, Caprini, and Lellouch, [Phys. Rev. D 82, 094020 (2010)](https://doi.org/10.1103/PhysRevD.82.094020)
 * (Erratum: [Phys. Rev. D 82, 099902 (2010)](https://doi.org/10.1103/PhysRevD.82.099902)).
 *
 * ### Parameter Interpretation
 * The constructor expects a flat list of coefficients. The required number of 
 * arguments depends on whether the daughter is a Scalar or Vector meson.
 *
 * #### Case 1: Scalar Daughter (@f$P \to P@f$, e.g., @f$B \to \pi, K@f$)
 * Requires **8 parameters** providing the expansion coefficients for @f$f_+@f$ and @f$f_0@f$:
 * | Index | Parameter | Description |
 * | :---: | :--- | :--- |
 * | 0-3 | @f$b^+_0, b^+_1, b^+_2, b^+_3@f$ | Coefficients for the @f$f_+@f$ form factor. |
 * | 4-7 | @f$b^0_0, b^0_1, b^0_2, b^0_3@f$ | Coefficients for the @f$f_0@f$ form factor. |
 *
 * #### Case 2: Vector Daughter (@f$P \to V@f$, e.g., @f$B \to \rho, K^*@f$)
 * Requires **11 parameters** for the Axial (@f$A@f$) and Vector (@f$V@f$) form factors:
 * | Index | Parameter | Description |
 * | :---: | :--- | :--- |
 * | 0-1   | @f$A_{0,1}, A_{0,2}@f$             | Higher-order coefficients for @f$A_0@f$. |
 * | 2-4   | @f$A_{1,0}, A_{1,1}, A_{1,2}@f$    | Coefficients for @f$A_1@f$. |
 * | 5-7   | @f$A_{12,0}, A_{12,1}, A_{12,2}@f$ | Coefficients for @f$A_{12}@f$. |
 * | 8-10  | @f$V_0, V_1, V_2@f$                | Coefficients for the Vector form factor @f$V@f$. |
 * * @note **Kinematic Constraint:** The coefficient @f$A_{0,0}@f$ is not an independent 
 * input. It is calculated internally to satisfy the kinematic correlation with 
 * @f$A_{12,0}@f$ at the point @f$q^2 = 0@f$.
 */
class EvtBCLFF : public EvtSemiLeptonicFF {
  public:
    /** constructor */
    EvtBCLFF( int numarg, double* arglist );

    /**
   * Scalar FF's. Implementation follows arXiv:1509.06938v3.
   *
   * For the scalar FF, the arglist in the constructor should contain 8 expansion parameters:
   * b+_0, b+_1, b+_2, b+_3, b0_0, b0_1, b0_2, b0_3
   *
   * @param parent
   * @param daughter
   * @param t  Momentum transfer, also called q2. q2 = (p_B - p_M)^2
   * @param fpf  f_+(q2).
   * @param f0f  f_0(q2).
   */
    void getscalarff( EvtId parent, EvtId daughter, double t, double,
                      double* fpf, double* f0f ) override;

    /**
   * Vector FF's. Implementation follows arXiv:1503.05534v3.
   * It is assumed that each expansion has three terms (hardcoded). However, this can be easily expanded or
   * generalized. It is not done, because this way we can check if the number of arguments in the decay file is the
   * correct one.
   *
   * For the vector FF, the arglist in the constructor should contain 11 expansion parameters:
   * A0_1, A0_2, A1_0, A1_1, A1_2, A12_0, A12_1, A12_2, V_0, V_1, V_2
   * Nota bene: A0_0 is correlated to A12_0.
   *
   * @param parent
   * @param daughter
   * @param t  Momentum transfer, also called q2. q2 = (p_B - p_M)^2
   * @param a1f  A1(q2)
   * @param a2f  A2(q2)
   * @param vf  V(q2)
   * @param a0f  A0(q2)
   */
    void getvectorff( EvtId parent, EvtId daughter, double t, double, double* a1f,
                      double* a2f, double* vf, double* a0f ) override;

    /// Not Implemented
    void gettensorff( EvtId parent, EvtId daughter, double t, double,
                      double* hf, double* kf, double* bp, double* bm ) override;

    /// Not Implemented
    void getbaryonff( EvtId, EvtId, double, double, double*, double*, double*,
                      double* ) override;

    /// Not Implemented
    void getdiracff( EvtId, EvtId, double, double, double*, double*, double*,
                     double*, double*, double* ) override;

    /// Not Implemented
    void getraritaff( EvtId, EvtId, double, double, double*, double*, double*,
                      double*, double*, double*, double*, double* ) override;

  private:
    /// Total number of parameters passed to the model
    int m_numBCLFFCoefficients;
    /// Parameters passed to the model; BCL expansion coefficients
    std::array<double, 19> m_BCLFFCoefficients;

    /// Mass of the 0- resonance for the parametrization of the vector FF
    static constexpr double m_resonance0Minus{ 5.279 };    //  * Unit.GeV
    /// Mass of the 1- resonance for the parametrization of the vector FF
    static constexpr double m_resonance1Minus{ 5.325 };    //  * Unit.GeV
    /// Mass of the 1+ resonance for the parametrization of the vector FF
    static constexpr double m_resonance1Plus{ 5.724 };    //  * Unit.GeV
};

#endif
