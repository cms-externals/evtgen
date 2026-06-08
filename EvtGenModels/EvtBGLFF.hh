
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

#ifndef EvtBGLFF_HH
#define EvtBGLFF_HH

#include "EvtGenBase/EvtSemiLeptonicFF.hh"

class EvtId;

/**
 * @class EvtBGLFF
 * @brief Form factor model for semileptonic B -> D(*) decays using the BGL z-expansion.
 *
 * @details This class provides the form factors for @f$B \to D \ell \nu@f$ and 
 * @f$B \to D^* \ell \nu@f$ with full mass dependence. It implements the Boyd-Grinstein-Lebed (BGL) 
 * parametrization, which uses a model-independent analyticity-based @f$z@f$-expansion.
 *
 * References:
 * - Scalar: [C.G. Boyd, B. Grinstein, R.F. Lebed, Phys. Rev. Lett. 74, 4603 (1995)](https://doi.org/10.1103/PhysRevLett.74.4603)
 * - Vector: [C.G. Boyd, B. Grinstein, R.F. Lebed, Phys. Rev. D 56, 6895 (1997)](https://doi.org/10.1103/PhysRevD.56.6895)
 * - Recent updates: [B. Grinstein, A. Kobach, Phys. Lett. B 771, 359 (2017)](https://doi.org/10.1016/j.physletb.2017.05.078)
 *
 * ### Parameter Interpretation
 *
 * #### Case 1: Scalar Daughter (@f$B \to D \ell \nu@f$)
 * Requires **8 input parameters** corresponding to the @f$N=3@f$ expansion for @f$f_+@f$ and @f$f_0@f$.
 * | Index | Parameter | Symbol | Description |
 * | :---: | :--- | :---: | :--- |
 * | 0-3 | `ap_0` to `ap_3` | @f$a_{p,n}@f$ | Coefficients for the Vector FF ($f_+$) |
 * | 4-7 | `a0_0` to `a0_3` | @f$a_{0,n}@f$ | Coefficients for the Scalar FF ($f_0$) |
 * *Note: Fits are based on Belle data [Phys. Rev. D 93, 032006 (2016)].*
 *
 * #### Case 2: Vector Daughter (@f$B \to D^* \ell \nu@f$, @f$\ell = e, \mu@f$)
 * Requires **6 input parameters** mapping to the coefficients for helicity amplitudes @f$g, f,@f$ and @f$F_1@f$.
 * | Index | Parameter | Expansion | Order |
 * | :---: | :--- | :--- | :--- |
 * | 0-1 | `a_0, a_1` | @f$g(z) = a_0 + a_1 z@f$ | @f$N=1@f$ |
 * | 2-3 | `b_0, b_1` | @f$f(z) = b_0 + b_1 z@f$ | @f$N=1@f$ |
 * | 4-5 | `c_1, c_2` | @f$F_1(z) = c_0 + c_1 z + c_2 z^2@f$ | @f$N=2@f$ |
 * *Note: Fits from private communication with Florian Bernlochner.*
 *
 * @note **Kinematic Constraint:** In the Vector case, @f$c_0@f$ is typically not an 
 * independent input; it is constrained by @f$b_0@f$ at the zero-recoil point ($z=0$) 
 * where @f$F_1(1) = (m_B - m_{D^*})f(1)@f$.
 * * @warning **Tau Leptons:** This model is **not** suitable for @f$B \to D^* \tau \nu@f$ 
 * decays because it lacks the @f$P_1@f$ (or @f$a_0^f@f$) amplitude required for the 
 * pseudo-scalar contribution necessary to account for the heavy lepton mass.
 */
class EvtBGLFF : public EvtSemiLeptonicFF {
  public:
    /** Default constructor */
    EvtBGLFF( double bglap_0, double bglap_1, double bglap_2, double bglap_3,
              double bgla0_0, double bgla0_1, double bgla0_2, double bgla0_3 );

    /** Default constructor */
    EvtBGLFF( double bgla_0, double bgla_1, double bglb_0, double bglb_1,
              double bglc_1, double bglc_2 );

    /** Returns scalar ffs */
    void getscalarff( EvtId parent, EvtId daught, double t, double mass,
                      double* fp, double* f0 ) override;

    /** Returns vector ffs */
    void getvectorff( EvtId parent, EvtId daught, double t, double mass,
                      double* a1f, double* a2f, double* vf,
                      double* a0f ) override;

    /** Returns tensor ffs */
    void gettensorff( EvtId, EvtId, double, double, double*, double*, double*,
                      double* ) override;

    /** Returns baryon ffs */
    void getbaryonff( EvtId, EvtId, double, double, double*, double*, double*,
                      double* ) override;

    /** Returns dirac ffs */
    void getdiracff( EvtId, EvtId, double, double, double*, double*, double*,
                     double*, double*, double* ) override;

    /** Returns tarita ffs */
    void getraritaff( EvtId, EvtId, double, double, double*, double*, double*,
                      double*, double*, double*, double*, double* ) override;

  private:
    /** 0th-order z expansion coeffieient for vector form factor: f_+  */
    double m_ap_0{ 0 };

    /** 1st-order z expansion coeffieient for vector form factor: f_+  */
    double m_ap_1{ 0 };

    /** 2nd-order z expansion coeffieient for vector form factor: f_+  */
    double m_ap_2{ 0 };

    /** 3rd-order z expansion coeffieient for vector form factor: f_+  */
    double m_ap_3{ 0 };

    /** 0th-order z expansion coeffieient for scalar form factor f_0   */
    double m_a0_0{ 0 };

    /** 1st-order z expansion coeffieient for scalar form factor f_0   */
    double m_a0_1{ 0 };

    /** 2nd-order z expansion coeffieient for scalar form factor f_0   */
    double m_a0_2{ 0 };

    /** 3rd-order z expansion coeffieient for scalar form factor f_0   */
    double m_a0_3{ 0 };

    /** B->D*lnu z expansion coefficients  */

    /** 0th-order z expansion coefficient for form factor g   */
    double m_a_0{ 0 };

    /** 1st-order z expansion coefficient for form factor g   */
    double m_a_1{ 0 };

    /** 0th-order z expansion coefficient for form factor f   */
    double m_b_0{ 0 };

    /** 1st-order z expansion coefficient for form factor f   */
    double m_b_1{ 0 };

    /** 1st-order z expansion coefficient for form factor F1   */
    double m_c_1{ 0 };

    /** 2nd-order z expansion coefficient for form factor F1   */
    double m_c_2{ 0 };
};
#endif
