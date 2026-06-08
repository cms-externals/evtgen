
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

#ifndef EvtHQET3FF_HH
#define EvtHQET3FF_HH

#include "EvtGenBase/EvtSemiLeptonicFF.hh"

class EvtId;

/**
 *
 * ### Physics Model
 * The form factors are expressed as functions of the recoil variable \f$ w \f$:
 * \f[ w = \frac{m_P^2 + m_D^2 - q^2}{2 m_P m_D} \f]
 * where \f$ w=1 \f$ corresponds to zero recoil. The model uses a power expansion 
 * around \f$ z(w) \f$ to describe the curvature of the form factors.
 *
 * ### Constructor Parameters
 * The model requires three physical parameters determined from experimental fits 
 * or Lattice QCD:
 * * | Parameter | Symbol | Description |
 * | :--- | :---: | :--- |
 * | `hqetv1_1` | \f$ V_1(1) \f$ or \f$ h_{A1}(1) \f$ | Form factor normalization at zero recoil (\f$ w=1 \f$). |
 * | `hqetrho2` | \f$ \rho^2 \f$ | The slope of the form factor at zero recoil. |
 * | `hqetdelta` | \f$ \Delta \f$ | Curvature/correction parameter for the sub-leading terms. |
 */

/**
 * @class EvtHQET3FF
 * @brief Form factor model for semileptonic \f$ D \f$ and \f$ D^* \f$ decays using CLN parameterization.
 *
 * @details This class implements the scalar and vector form factors with full mass 
 * dependence, specially important for studies involving \f$ \tau \f$ leptons or 
 * \f$ V_{cx} \f$ measurements. The parameterization is based on the dispersion 
 * relations and Heavy Quark Effective Theory (HQET) constraints derived in:
 * * I. Caprini, L. Lelluch, and M. Neubert, 
 * [Nucl. Phys. B 530, 153 (1998)](https://doi.org/10.1016/S0550-3213(98)00350-2).
 *
 * The model requires input parameters determined from experimental fits 
 * or Lattice QCD. The number of inputs depends on the spin of the child meson.
 * * ### Parameter Mapping
 * * | Constructor Arg | Scalar Daughter (\f$P \to P\f$) | Vector Daughter (\f$P \to V\f$) |
 * | :--- | :--- | :--- |
 * | `hqetv1_1` | \f$ V_1(1) \f$ (Normalization) | \f$ h_{A1}(1) \f$ (Normalization) |
 * | `hqetrho2` | \f$ \rho^2 \f$ (Slope) | \f$ \rho^2 \f$ (Slope) |
 * | `hqetdelta` | \f$ \Delta \f$ (Curvature) | \f$ R_0(1) \f$ (0th form-factor ratio) |
 * | *N/A* | *N/A* | \f$ R_1(1) \f$ (1st form-factor ratio) |
 * | *N/A* | *N/A* | \f$ R_2(1) \f$ (2nd form-factor ratio) |
 *
 * ### Physics Logic
 * - **Scalar:** Uses the \f$ z(w) \f$ expansion for the \f$ V_1 \f$ form factor.
 * - **Vector:** Implements the \f$ h_{A1}(w) \f$ normalization along with the 
 * recoil-dependent ratios \f$ R_1(w) \f$ and \f$ R_2(w) \f$.
 */
class EvtHQET3FF : public EvtSemiLeptonicFF {
  public:
    /** Default constructor */
    EvtHQET3FF( double hqetha1_1, double hqetrho2, double hqetr0_1,
                double hqetr1_1, double hqetr2_1 );

    /** Default constructor */
    EvtHQET3FF( double hqetv1_1, double hqetrho2, double hqetdelta );

    /** Returns vector ffs */
    void getvectorff( EvtId parent, EvtId daught, double t, double mass,
                      double* a1f, double* a2f, double* vf, double* a0f );

    /** Returns scalar ffs */
    void getscalarff( EvtId parent, EvtId daught, double t, double mass,
                      double* fp, double* f0 );

    /** Returns tensor ffs */
    void gettensorff( EvtId, EvtId, double, double, double*, double*, double*,
                      double* );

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
    /** Normalisation of leading FF */
    double m_ha1_1{ 0.0 };

    /** Normalisation of leading scalar FF */
    double m_v1_1{ 0.0 };

    /** CLN slope of leading FF */
    double m_rho2{ 0.0 };

    /** Normalisation of R0(w=1) */
    double m_r0_1{ 0.0 };

    /** Normalisation of R1(w=1) */
    double m_r1_1{ 0.0 };

    /** Normalisation of R2(w=1) */
    double m_r2_1{ 0.0 };

    /** Normalisation of scalar FF */
    double m_d1_1{ 0.0 };
};
#endif
