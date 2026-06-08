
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

#ifndef EvtLLSWFF_HH
#define EvtLLSWFF_HH

#include "EvtGenBase/EvtSemiLeptonicFF.hh"

class EvtId;

/**
 * @class EvtLLSWFF
 * @brief Form factor model for semileptonic B decays to orbitally excited charmed mesons (D**).
 *
 * @details This class implements the LLSW parametrization for @f$B \to D^{**} \ell \nu@f$ transitions, 
 * accounting for $1/m_Q$ corrections and the different Isgur-Wise functions for the 
 * @f$s_l=1/2@f$ and @f$s_l=3/2@f$ doublets.
 *
 * Based on:
 * - Leibovich, Ligeti, Stewart, and Wise, [Phys. Rev. D 57, 308 (1998)](https://doi.org/10.1103/PhysRevD.57.308)
 *
 * ### Parameter Interpretation
 * The number and meaning of the arguments provided in the decay card depend on the 
 * spin/parity of the daughter meson.
 *
 * #### Case 1: Scalar / Broad States (@f$s_l=1/2@f$ doublet: @f$D_0^*, D_1'@f$)
 * Requires at least **3 parameters**:
 * | Index | Parameter | Symbol | Description |
 * | :---: | :--- | :---: | :--- |
 * | 0 | `tau_w1` | @f$ \tau(1) @f$ | Normalization of the Isgur-Wise function at zero recoil. |
 * | 1 | `tau_wp` | @f$ \tau'(1) @f$ | Slope of the Isgur-Wise function at zero recoil. |
 * | 2 | `zeta_1` | @f$ \zeta_1 @f$ | Correction parameter for the @f$s_l=1/2@f$ doublet. |
 *
 * #### Case 2: Vector and Tensor / Narrow States (@f$s_l=3/2@f$ doublet: @f$D_1, D_2^*@f$)
 * Requires at least **4 parameters**:
 * | Index | Parameter | Symbol | Description |
 * | :---: | :--- | :---: | :--- |
 * | 0 | `tau_w1` | @f$ \tau(1) @f$ | Normalization of the Isgur-Wise function at zero recoil. |
 * | 1 | `tau_wp` | @f$ \tau'(1) @f$ | Slope of the Isgur-Wise function at zero recoil. |
 * | 2 | `tau_1`  | @f$ \tau_1 @f$  | $1/m_Q$ correction parameter. |
 * | 3 | `tau_2`  | @f$ \tau_2 @f$  | $1/m_Q$ correction parameter. |
 */
class EvtLLSWFF : public EvtSemiLeptonicFF {
  public:
    /** Default constructor */
    EvtLLSWFF( double tau_w1, double tau_wp, double zeta_1 );

    /** Default constructor */
    EvtLLSWFF( double tau_w1, double tau_wp, double tau_1, double tau_2 );

    /** Returns vector ffs */
    void getvectorff( EvtId, EvtId, double t, double mass, double* a1f,
                      double* a2f, double* vf, double* a0f );

    /** Returns scalar ffs */
    void getscalarff( EvtId, EvtId, double t, double mass, double* fp,
                      double* f0 );

    /** Returns tensor ffs */
    void gettensorff( EvtId, EvtId, double t, double mass, double* hf,
                      double* kf, double* bpf, double* bmf );

    /** Returns baryon ffs */
    void getbaryonff( EvtId, EvtId, double, double, double*, double*, double*,
                      double* );

    /** Returns dirac ffs */
    void getdiracff( EvtId, EvtId, double, double, double*, double*, double*,
                     double*, double*, double* );

    /** Returns rarita ffs */
    void getraritaff( EvtId, EvtId, double, double, double*, double*, double*,
                      double*, double*, double*, double*, double* );

  private:
    /** Isgur-Wise function */
    double IsgurWiseFunction( double w ) const;

    /** D0 form factor g+ */
    double gpD0( double w ) const;

    /** D0 form factor g- */
    double gmD0( double w ) const;

    /** D1* form factor gV1 */
    double gV1D1p( double w ) const;

    /** D1* form factor gV2 */
    double gV2D1p( double w ) const;

    /** D1* form factor gV3 */
    double gV3D1p( double w ) const;

    /** D1* form factor gA */
    double gAD1p( double w ) const;

    /** D1 form factor fV1 */
    double fV1D1( double w ) const;

    /** D1 form factor fV2 */
    double fV2D1( double w ) const;

    /** D1 form factor fV3 */
    double fV3D1( double w ) const;

    /** D1 form factor fA */
    double fAD1( double w ) const;

    /** D2 form factor kA1 */
    double kA1D2( double w ) const;

    /** D2 form factor kA2 */
    double kA2D2( double w ) const;

    /** D2 form factor kA3 */
    double kA3D2( double w ) const;

    /** D2 form factor kV */
    double kVD2( double w ) const;

    /** doubles to store normalization of IW function */
    double m_tau_w1{ 0.0 };

    /** doubles to slope of IW function */
    double m_tau_wp{ 0.0 };

    /** doubles to store normalizations of sub-leading IW functions  */
    double m_zeta_1{ 0.0 };

    /** doubles to store normalizations of sub-leading IW functions  */
    double m_tau_1{ 0.0 };

    /** doubles to store normalizations of sub-leading IW functions  */
    double m_tau_2{ 0.0 };

    /** doubles to store b quark mass */
    const double m_mb{ 4.2 };

    /** doubles to store b quark mass */
    const double m_mc{ 1.4 };

    /** doubles to store mass differences */
    const double m_L{ 0.40 };

    /** doubles to store mass differences */
    const double m_Ls{ 0.76 };

    /** doubles to store mass differences */
    const double m_Lp{ 0.80 };

    /** doubles to store chromomagnetic terms for narrow states  */
    const double m_eta_1{ 0.0 };

    /** doubles to store chromomagnetic terms for narrow states  */
    const double m_eta_2{ 0.0 };

    /** doubles to store chromomagnetic terms for narrow states  */
    const double m_eta_3{ 0.0 };

    /** doubles to store chromomagnetic terms for narrow states  */
    const double m_eta_b{ 0.0 };

    /** doubles to store chromomagnetic terms for broad states  */
    const double m_chi_1{ 0.0 };

    /** doubles to store chromomagnetic terms for broad states  */
    const double m_chi_2{ 0.0 };

    /** doubles to store chromomagnetic terms for broad states  */
    const double m_chi_b{ 0.0 };
};
#endif
