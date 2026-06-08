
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

#ifndef EVTBTOXSGAMMAKAGAN_HH
#define EVTBTOXSGAMMAKAGAN_HH

#include "EvtGenBase/EvtConst.hh"

#include "EvtGenModels/EvtBtoXsgammaAbsModel.hh"

#include <cmath>
#include <vector>

/**
 * @namespace EvtBtoXsgammaKaganFunctions
 * @brief Utility functions for the Kagan-Neubert @f$B \to X_s \gamma@f$ model.
 *
 * @details This namespace contains the perturbative spectral functions and their 
 * convolutions with the B-meson shape function (Fermi motion). These are 
 * implemented as standalone functions within a namespace to provide raw 
 * function pointers for EvtGen's numerical integrators while avoiding 
 * global namespace pollution.
 *
 * Reference:
 * - Kagan and Neubert, [Eur. Phys. J. C 7, 5-27 (1999)](https://doi.org/10.1007/s100529800959)
 */
namespace EvtBtoXsgammaKaganFunctions {

    /** @name Perturbative Spectral Functions
     * Core loop-level contributions from the Wilson coefficients.
     * @{ */
    double ReG( const double y );    ///< Real part of the vertex function @f$G(y)@f$.
    double ImG( const double y );    ///< Imaginary part of the vertex function @f$G(y)@f$.
    double s77( const double y );    ///< Self-correction term for the magnetic dipole operator @f$O_7@f$.
    double s88( const double y, const double mb,
                const double ms );    ///< Self-correction term for the chromomagnetic dipole operator @f$O_8@f$.
    double s78( const double y );    ///< Interference term between @f$O_7@f$ and @f$O_8@f$.
    double s22Func( const double var,
                    const std::vector<double>& coeffs );    ///< @f$O_2-O_2@f$ contribution.
    double s27Func( const double var,
                    const std::vector<double>& coeffs );    ///< @f$O_2-O_7@f$ interference.
    double delta( const double y,
                  const double alphasMu );    ///< Derivative of Sudakov factor (smeared delta-function).
    /** @} */

    /** @name Convoluted Fermi Motion Functions
     * Functions that incorporate the non-perturbative B-meson shape function.
     * @{ */

    /** @brief Convolution of the @f$\Delta@f$ correction with the shape function. */
    double deltaFermiFunc( const double x, const std::vector<double>& coeffs1,
                           const std::vector<double>& coeffs2,
                           const std::vector<double>& coeffs3 );

    /** @brief Convolution of the @f$O_7-O_7@f$ term with the shape function. */
    double s77FermiFunc( const double x, const std::vector<double>& coeffs1,
                         const std::vector<double>& coeffs2 );

    /** @brief Convolution of the @f$O_8-O_8@f$ term with the shape function. */
    double s88FermiFunc( const double x, const std::vector<double>& coeffs1,
                         const std::vector<double>& coeffs2,
                         const std::vector<double>& coeffs3 );

    /** @brief Convolution of the @f$O_7-O_8@f$ term with the shape function. */
    double s78FermiFunc( const double x, const std::vector<double>& coeffs1,
                         const std::vector<double>& coeffs2 );

    /** @brief Combined spectral function convolution. */
    double sFermiFunc( const double x, const std::vector<double>& coeffs1,
                       const std::vector<double>& coeffs2,
                       const std::vector<double>& coeffs3,
                       const std::vector<double>& coeffs4 );

    /** @brief The base B-meson shape function (Fermi motion). */
    double fermiFunc( const double x, const std::vector<double>& coeffs );
    /** @} */

    /** @name Utilities
     * @{ */
    /** @brief Interpolation helper for pre-computed arrays. */
    double getArrayVal( const double xp, const unsigned int nInterval,
                        const double xMin, const double xMax,
                        const std::vector<double>& array );
    /** @} */
}    // namespace EvtBtoXsgammaKaganFunctions

/**
 * @class EvtBtoXsgammaKagan
 * @brief Implementation of the Kagan-Neubert model for non-resonant @f$ B \to X_s \gamma @f$ decays.
 *
 * @details This model performs two-body non-resonant decays where the hadronic mass (@f$ M_{X_s} @f$) 
 * spectrum is generated based on the Kagan-Neubert approach. It accounts for the photon energy 
 * spectrum and hadronic mass distribution using various shape functions.
 *
 * For model details and input parameter definitions, see:
 * - Kagan and Neubert, [Phys.Rev.D 58 (1998) 094012](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.58.094012)
 * - [arXiv:hep-ph/9805303](https://arxiv.org/abs/hep-ph/9805303)
 *
 * ### Decay Card Arguments
 * The model accepts the following ordered optional parameters. If not specified, 
 * standard defaults are used.
 *
 * The input parameters are 1:fermi_model, 2:mB, 3:mb, 4:mu, 5:lam1,
 * 6:delta, 7:z, 8:nIntervalS, 9:nIntervalmH. Choosing fermi_model=1
 * uses an exponential shape function, fermi_model=2 uses a gaussian
 * shape function and fermi_model=3 a roman shape function. The complete mass
 * spectrum for a given set of input parameters is calculated from
 * scratch in bins of nIntervalmH (@f$ N_m @f$). 
 * The s22, s27 and s28 coefficients are calculated
 * in bins of nIntervalS (@f$ N_{\alpha} @f$). 
 *
 * | Index | Parameter | Description | Default |
 * | :---: | :--- | :--- | :--- |
 * | 1 | `fermi_model` | Fermi shape function: 1=Exponential, 2=Gaussian, 3=Roman | 1 |
 * | 2 | @f$ m_B @f$ | @f$ B @f$ meson mass [GeV/@f$c^2@f$] | 5.27885 |
 * | 3 | @f$ m_b @f$ | @f$ b @f$ quark mass [GeV/@f$c^2@f$] | 4.80 |
 * | 4 | @f$ \mu @f$ | Renormalisation scale [GeV] | 4.80 |
 * | 5 | @f$ \lambda_1 @f$ | HQET parameter @f$ \lambda_1 @f$ | -0.3 |
 * | 6 | @f$ \delta @f$ | Photon energy cutoff @f$\delta@f$ | 0.9 |
 * | 7 | @f$ z @f$ | Mass ratio @f$z = (m_c/m_b)^2@f$ | 0.084 |
 * | 8 | @f$ N_{\alpha} @f$ | Number of spectral integration intervals (@f$ s_{22}, s_{27}, s_{28} @f$) | 100 |
 * | 9 | @f$ N_m @f$ | Number of intervals for hadronic mass spectrum calculation | 80 |
 * | 10 | @f$ m_{H}^{min} @f$ | Minimum hadronic mass cut-off [GeV/@f$c^2@f$] (Optional) | 1.1 |
 * | 11 | @f$ m_{H}^{max} @f$ | Maximum hadronic mass cut-off [GeV/@f$c^2@f$] (Optional) | 4.5 |
 *
 * @note **Performance & Threading:** * Because the model involves intensive numerical integration, the hadronic mass spectra are 
 * computed from scratch during the first call to the `init()` method. To optimize execution, 
 * these results are cached internally. Subsequent instances (e.g., decaying both @f$ B^0 @f$ 
 * and @f$ \bar{B}^0 @f$) will reuse the pre-calculated spectrum.
 *
 * ### Example Usage
 * @code
 * # Example with default parameters, Gaussian shape and custom mass cuts
 * Decay B0
 * 1.000  Xsd  gamma  BTOXSGAMMA 2 2 5.279 4.80 4.8 -0.3 0.9 0.084 100 80 1.1 4.5;
 * Enddecay
 * @endcode
 */
class EvtBtoXsgammaKagan : public EvtBtoXsgammaAbsModel {
  public:
    /**
     * @brief Initializes the Kagan-Neubert model with parameters from the decay card.
     * * @details This method handles three initialization modes based on the number of arguments:
     * - **1 Argument:** Uses default physics parameters with a minimum hadronic mass @f$m_{H,min} = 1.1@f$ GeV.
     * - **10 Arguments:** Custom physics parameters (Fermi function type, masses, scales, and integration 
     * intervals) but uses default @f$m_H@f$ range.
     * - **12 Arguments:** Full customization including explicit @f$m_{H,min}@f$ and @f$m_{H,max}@f$ limits.
     *
     * The function validates that @f$m_H@f$ limits are within physical boundaries (above @f$K\pi@f$ threshold 
     * and below 4.5 GeV) and triggers `computeHadronicMass()` to populate look-up tables.
     *
     * @param nArg Number of arguments passed from the decay card.
     * @param args Array of double-precision parameters:
     * - `args[1]`: Fermi Function type (1=Exp, 2=Gauss)
     * - `args[2]`: @f$B@f$ meson mass [GeV]
     * - `args[3]`: @f$b@f$-quark mass [GeV]
     * - `args[4]`: Renormalization scale @f$\mu@f$ [GeV]
     * - `args[5]`: HQET parameter @f$\lambda_1@f$
     * - `args[6]`: Photon energy cutoff @f$\delta@f$
     * - `args[7]`: Mass ratio @f$z = (m_c/m_b)^2@f$
     * - `args[8]`: Number of spectral integration intervals
     * - `args[9]`: Number of hadronic mass intervals
     * - `args[10]`: Custom @f$m_{H,min}@f$ (Optional, requires nArg=12)
     * - `args[11]`: Custom @f$m_{H,max}@f$ (Optional, requires nArg=12)
     *
     * @note If invalid @p nArg counts or unphysical mass ranges are provided, the model 
     * will report an error and abort execution.
     */
    void init( int nArg, double* args ) override;

    /**
     * @brief Samples a hadronic mass @f$m_H@f$ for the current event.
     * @details Performs a random lookup from the pre-computed spectral distributions
     * generated by computeHadronicMass(). This mass is used to define the 
     * kinematics of the @f$X_s@f$ system.
     * @param code Optional identifier for the decay mode or particle type.
     * @return The sampled hadronic mass [GeV].
     */
    double getMass( const int code ) const override;

  private:
    /**
     * @brief Pre-calculates the hadronic mass spectrum @f$d\Gamma/dm_H@f$.
     * @details Computes the spectral shape by performing the convolution of 
     * perturbative Wilson coefficients with the Fermi motion shape function. 
     * This method is called exactly once during the model initialization phase 
     * to populate the internal look-up tables (m_massHad and m_brHad).
     */
    void computeHadronicMass();

    /**
     * @brief Calculates and updates the NLO Wilson Coefficients.
     * @details Computes @f$C_7^{eff}(\mu)@f$, @f$C_8^{eff}(\mu)@f$, and @f$C_2(\mu)@f$ at the 
     * renormalization scale @f$\mu@f$. Results are stored in the corresponding 
     * class member objects.
     */
    void CalcWilsonCoeffs();

    /**
     * @brief Computes the running strong coupling constant @f$\alpha_s(Q)@f$.
     * @param scale The energy scale @f$Q@f$ in GeV.
     * @return The value of @f$\alpha_s@f$ at the specified scale using NLO evolution.
     */
    double CalcAlphaS( const double scale ) const;

    /**
     * @brief Calculates the total @f$\Delta@f$ correction to the photon spectrum.
     * @return The dimensionless @f$\Delta@f$ factor as defined in the Kagan-Neubert model.
     */
    double calcDelta() const;

    /**
     * @brief Computes the @f$F(z)@f$ auxiliary phase-space factor.
     * @param z The mass ratio squared, @f$(m_c/m_b)^2@f$.
     * @return The value of the @f$F(z)@f$ kinematic factor.
     */
    double Fz( const double z ) const;

    /**
     * @brief Calculates the Spence's function (Dilogarithm) @f$Li_2(y)@f$.
     * @details Implemented as the power series: @f$\sum_{k=1}^{\infty} \frac{z^k}{k^2}@f$.
     * Matches the standard Mathematica `PolyLog[2, y]` implementation.
     * @param y The argument for the dilogarithm function.
     */
    double diLogMathematica( const double y ) const;

    /** @name Fundamental Physics Constants
     * Fixed values used in the Kagan-Neubert Wilson coefficient calculations.
     */
    ///@{
    static constexpr double m_mW = 80.33;    ///< W boson mass [GeV]
    static constexpr double m_mt = 175.0;    ///< Top quark mass [GeV]
    static constexpr double m_alpha =
        1. / 137.036;    ///< Fine structure static constexprant
    static constexpr double m_rer8 =
        ( 44. / 9. ) -
        ( 8. / 27. ) * ( EvtConst::pi * EvtConst::pi );    ///< NLO term for O8
    static constexpr double m_r7 =
        ( -10. / 3. ) -
        ( 8. / 9. ) * ( EvtConst::pi * EvtConst::pi );    ///< NLO term for O7
    static constexpr double m_gam77 = 32. / 3.;    ///< Anomalous dimension gamma_77
    static constexpr double m_gam27 = 416. /
                                      81.;    ///< Anomalous dimension gamma_27
    static constexpr double m_gam87 = -32. /
                                      9.;    ///< Anomalous dimension gamma_87
    static constexpr double m_lam2 = .12;    ///< HQET parameter lambda_2 [GeV^2]
    static constexpr double m_beta0 = 23. / 3.;    ///< QCD beta function beta_0
    static constexpr double m_beta1 = 116. / 3.;    ///< QCD beta function beta_1
    static constexpr double m_alphasmZ = .118;      ///< Alpha_s at the Z pole
    static constexpr double m_mZ = 91.187;          ///< Z boson mass [GeV]
    ///@}

    /** @name User-Tunable Input Parameters
     * Parameters usually initialized via the decay card.
     */
    ///@{
    int m_fermiFunction =
        1;    ///< Choice of Fermi shape function (1=Exponential, 2=Gaussian)
    double m_mB = 5.27885;     ///< B meson mass [GeV]
    double m_mb = 4.8;         ///< b-quark mass (polling scale) [GeV]
    double m_mu = 4.8;         ///< Renormalization scale mu [GeV]
    double m_lam1 = -0.3;      ///< HQET parameter lambda_1 [GeV^2]
    double m_delta = 0.9;      ///< Photon energy cutoff parameter
    double m_z = 0.084;        ///< Ratio (m_c/m_b)^2
    int m_nIntervalS = 100;    ///< Number of intervals for spectral integration
    int m_nIntervalMH = 80;    ///< Number of intervals for hadronic mass
    double m_mHmin = 0.6373;    ///< Minimum hadronic mass (K pi threshold) [GeV]
    double m_mHmax = 4.5;       ///< Maximum hadronic mass [GeV]
    ///@}

    /** @name Derived Parameters
     * Parameters calculated internally based on the primary inputs.
     */
    ///@{
    double m_ms;             ///< Calculated s-quark mass [GeV]
    double m_lambdabar;      ///< Calculated Lambda_bar [GeV]
    double m_fz;             ///< Function of z used in O2 contributions
    double m_rer2;           ///< Real part of O2-O7 interference
    double m_kappabar;       ///< NLO correction scale
    double m_kSLemmu;        ///< Semi-leptonic normalization factor
    double m_alphasmW;       ///< Alpha_s at the W scale
    double m_alphasmt;       ///< Alpha_s at the top scale
    double m_alphasmu;       ///< Alpha_s at the scale mu
    double m_alphasmubar;    ///< Running alpha_s used in integration
    double m_etamu;          ///< Ratio alpha_s(mW)/alpha_s(mu)
    ///@}

    /** @name Effective Wilson Coefficients
     * Coefficients calculated at the renormalization scale @f$\mu@f$.
     * References the @f$O_2@f$ (current-current), @f$O_7@f$ (magnetic), and @f$O_8@f$ (chromomagnetic) operators.
     */
    ///@{
    double m_c2mu;    ///< Wilson coefficient @f$C_2(\mu)@f$
    double m_c70mu;    ///< Leading-order (LO) effective coefficient @f$C_7^{(0)eff}(\mu)@f$
    double m_c80mu;    ///< Leading-order (LO) effective coefficient @f$C_8^{(0)eff}(\mu)@f$
    double m_c71mu;    ///< Next-to-leading-order (NLO) correction to @f$C_7^{eff}(\mu)@f$
    double m_c7emmu;    ///< Total effective magnetic dipole coefficient @f$C_7^{eff}(\mu)@f$
    ///@}

    /** @name Hadronic Mass and Branching Ratio Tables
     * Vectors used for the discrete integration and sampling of the X_s spectrum.
     */
    ///@{
    std::vector<double> m_mHVect;    ///< Grid of hadronic mass points for integration [GeV]
    std::vector<double> m_massHad;    ///< Tabulated hadronic mass values for the final spectrum [GeV]
    std::vector<double> m_brHad;    ///< Corresponding differential branching fractions dBr/dmH
    ///@}
};

#endif
