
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

#ifndef VARIABLE_FACTORY_HH
#define VARIABLE_FACTORY_HH

#include "testConfig.hh"

#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtVector4R.hh"

#include <functional>
#include <map>
#include <string>

/**
 * @struct VariableContext
 * @brief Unified data container for single variable calculations.
 * @details This structure is a "snapshot" of the relevant particles and their 
 * kinematics for a specific variable calculation. It is populated by the 
 * @ref VariableFactory before a calculator lambda is executed.
 * The context provides both raw particle pointers and cached 4-momenta to:
 * 1. Eliminate repeated virtual function calls to `getP4()`.
 * 2. Standardise calculations across different reference frames (Lab vs. Parent).
 * 3. Support FSR-sensitive variables by providing "before" and "after" radiation states.
 */
struct VariableContext {
    /** @brief The reference particle for the calculation. 
     * @note This may be the parent of the whole decay chain or an intermediate resonance
     * identified by the variable name (e.g., the first child as in "cosHel_daug1"). */
    const EvtParticle* parent{ nullptr };

    /** @name Target Particles
     * These are the specific children or grandchildren identified by the 1-based indices
     * "d1" and "d2" (see below).
     */
    ///@{
    const EvtParticle* part1{
        nullptr };    ///< First target particle (optional, set by "d1").
    const EvtParticle* part2{
        nullptr };    ///< Second target particle (optional, set by "d2").

    ///< For 3-body decays, the child that is either "d1" or "d2" (if "d1" differs from "d2"), otherwise the last child.
    const EvtParticle* part3{ nullptr };
    ///@}

    /** @brief The base name of the variable (e.g., "cosHel", "mass"). */
    std::string baseName;

    /** @brief 1-based indices parsed from the "variable" in "histograms" 
     * using key words (e.g.,  "d1" : 1, "d2" : 2). Index 0 means no child selection. */
    int d1, d2;

    /** @name Cached Kinematics in Parent Rest Frame
     * 4-momenta boosted into the rest frame of @ref parent.
     */
    ///@{
    EvtVector4R p1, p2, p3;
    ///@}

    /** @name Cached Kinematics in Laboratory Frame
     * Standard 4-momenta as measured in the lab frame.
     */
    ///@{
    EvtVector4R p1_lab, p2_lab, p3_lab;
    ///@}

    /** @name FSR-Corrected Kinematics
     * 4-momenta in the Lab frame *before* any Final State Radiation was applied.
     * Useful for validating radiation models or calculating "true" resonance masses.
     */
    ///@{
    EvtVector4R p1_lab_beforeFSR, p2_lab_beforeFSR, p3_lab_beforeFSR;
    ///@}
};

/**
 * @class VariableFactory
 * @brief Decouples variable string names from physics calculation logic.
 * @details This factory maintains a registry of string-to-calculator mappings. 
 * Calculations are performed via the public getValue() function.
 * @note **Automatic Absolute Values**: Prefixing any name with "abs" and 
 *   capitalizing the first letter (e.g., "cosTheta" -> "absCosTheta") 
 *   automatically returns the absolute value.
 * @note **Indices (d1, d2)**: References to @p d1 and @p d2 below refer to 
 *   the 1-based indices of daughters as defined in the provided JSON configuration.
 * @section var_list Supported Variables
 * @subsection var_basic Identifiers and Topology
 * - "prob": The decay probability for the specified parent particle.
 * - "id": The StdHep (PDG) ID of child @p d1. If @p d1 is not provided, returns the parent ID.
 * - "channel": Returns the integer index of the decay channel for child @p d1. 
 * If @p d1 is not provided, it returns the decay channel index of the parent particle.
 * - "decayWeight": Returns the branching fraction weight for child @p d1. 
 * The value is retrieved from the alternative decay table corresponding to the 
 * @c table_index defined in the JSON configuration. If @p d1 is not provided, 
 * it returns the weight for the parent particle.
 * - "decayChainWeight": Returns the cumulative product of weights for the full 
 * decay tree starting from child @p d1. The calculation uses the @c table_index 
 * from the JSON configuration and is computed recursively (see @ref EvtParticle::decayChainWeight), 
 * applying the configured filter function. If @p d1 is not provided, 
 * it returns the total decay chain weight for the parent particle.
 * - "nDaug": Number of daughters for the specified parent particle.
 * - "particleType": Category of child @p d1 (or parent if @p d1 null): 
 *    0: Lepton, 1: Photon, 2: Charged Pion, 3: Neutral Pion, 4: Charged Kaon, 
 *    5: Neutral Kaon, 6: Charged D, 7: Neutral D, 8: Light Baryon, 10: Other.
 * - "lifetime": Lifetime of particle @p d1 in picoseconds (ps).
 * - "deltaT": Lifetime difference between particles @p d1 and @p d2.
 * - "decTime": Decay time of particle @p d1 in ps (using position of 1st decay product).
 * @subsection var_kin Kinematics (momenta & mass)
 * - "p", "pSq": Magnitude of 3-momentum ($|\vec{p}|$ or $|\vec{p}|^2$) in the **parent's rest frame**.
 * - "px", "py", "pz": X, Y, Z components of 3-momentum in the **parent's rest frame**.
 * - "pSumSq": Invariant mass squared of the 4-momentum sum of @p d1 and @p d2.
 * - "pDiffSq": Invariant mass squared of the 4-momentum difference of @p d1 and @p d2.
 * - "pLab", "pLabSq": Magnitude of 3-momentum ($|\vec{p}|$ or $|\vec{p}|^2$) in the **lab frame**.
 * - "pxLab", "pyLab", "pzLab": X, Y, Z components of 3-momentum in the **lab frame**.
 * - "parMass": Invariant mass of the specified parent.
 * - "mass", "massSq": Invariant mass (or squared) of @p d1 + @p d2. If @p d2 is null, uses only @p d1.
 * - "mass3": Invariant mass of the first three children in the decay.
 * - "mass3_specified": Invariant mass of 3 children: 
 *   the first one is given by the index @p d1, 
 *   the second one by the index @p d1 + 1, 
 *   and the third one by the index @p d2.
 * - "E": Energy of @p d1 in its **parent's rest frame**.
 * - "E_over_Eparent": Energy ratio $E(d1) / E(parent)$ in the parent's rest frame.
 * - "E_over_Eparent_over05": Same as "E_over_Eparent", but returns NaN if ratio is not > 0.5 (or < 0.5).
 * - "totE_over_Mparent": Combined energy of @p d1 and @p d2 relative to parent mass (lab frame).
 * @subsection var_angular Angular variables & Helicity
 * - "cosTheta": Polar angle ($\cos\theta$) of child @p d1 in the parent's rest frame.
 * - "cosTheta3": Polar angle of the first three child combination (1+2+3) in the parent's rest frame.
 * - "phi": Azimuthal angle ($\phi$) of child @p d1 in the parent's rest frame.
 * - "pseudoRapidity": Pseudorapidity ($\eta$) of child @p d1 in the parent's rest frame.
 * - "decayangle": Helicity angle of daughter @p d1. Calculated in the 
 *   rest frame of the (@p d1 + @p d2) system, relative to the @p parent direction.
 * - "decayangle3": Helicity angle of the combined (@p d1 + @p d2) system. Calculated in 
 *   the rest frame of the (@p d1 + @p d2 + @p d3) system, relative to the @p parent direction.
 * - "decayangle_BTO4PI": Helicity angle of daughter @p d1 within a sub-resonance.
 *   Calculated in the rest frame of the (@p d1 + @p d2) system, 
 *   relative to the (@p d1 + @p d2 + @p d3) direction.
 *   Used for $B \to a_1(\to \rho \pi) \pi$ decays simulated with the BTO4PI_CP model. 
 * - "cosHel": Helicity angle. If @p d1 and @p d2 are provided, returns the angle between @p d1 
 *   in the resonance (d1,d2) rest frame and the resonance in the lab frame. 
 *   If only @p d1 is provided, returns 
 *   the angle between the first child of @p d1 in the @p d1 rest frame 
 *   and @p d1 in its **parent's rest frame**.
 * - "cosHelTau": Cosine of the helicity angle for $B \to X \nu_1 \tau (\to \pi \nu_2)$ topologies. 
 *   Specifically, the angle between the $\pi$ momentum and 
 *   the opposite $W$ momentum (defined as $-[\nu_1 + \tau]$) 
 *   in the $\tau$ rest frame. Note: @p d1 must be the $\tau$ index; 
 *   the last daughter's momentum is assumed to be the neutrino.
 * - "cosHelDiTau": Cosine of the helicity angle for symmetric topologies like 
 *   $B \to \tau(\pi \nu) \tau(\pi \nu)$, $B \to \phi(KK) \ell\ell$, or $B \to 4\pi$. 
 *   Returns the angle between the $\pi$ momentum and the opposite $B$ momentum 
 *   in the $\tau$ rest frame. 
 *   @p d1 must match the $\tau$ index.
 * - "cosHelDiTau_over05": Identical to "cosHelDiTau", but returns NaN if the cosine of the helicity angle 
 *   associated with the accompanying $\tau$ is not above 0.5.
 * - "cosHelDiTau_under05": Identical to "cosHelDiTau", but returns NaN if the cosine of the helicity angle 
 *   associated with the accompanying $\tau$ is not below 0.5.
 *   between an FSR photon and the decay axis.
 * - "cosAcoplanarityAngle": Cosines of "acoplanarityAngle". 
 * - "acoplanarityAngle": Angle between two decay planes in the mother's rest frame. For 3-body, 
 *   builds intermediate (2+3); for 4-body, builds (1+2) and (3+4).
 * - "chi": Specific acoplanarity for 4-body decays using all daughters and parent 4-momentum.
 * @subsection var_dalitz Dalitz & Specialized resonance variables
 * - "mPrime", "thetaPrime": Square Dalitz-plot variables (transformed mass and helicity).
 * - "cosThetaResNorm": For $P \to R p_4 \to (p_1 p_2 p_3) p_4$. Angle between the normal of 
 *   the $R \to p_1 p_2 p_3$ plane and bachelor $p_4$ in the $R$ rest frame.
 * - "cosBetaRes": For $P \to p_1 p_2 p_3$, angle between $p_1$ and $p_3$ in the $(p_1+p_2)$ rest frame.
 * @subsection var_fsr Final State Radiation (FSR)
 * - "nFSRPhotons": Count of FSR photons passing fiducial cuts (if cuts are provided).
 * - "totalFSREnergy": Summed energy of all FSR photons passing cuts.
 * - "minFSREnergy" / "maxFSREnergy": Energy of the softest / hardest FSR photon in the event.
 * - "decAxisDeltaPhi": Azimuthal separation $\Delta\phi$ wrt. decay axis. 
 * - "decAxisDeltaEta": Separation in $\Delta\eta$ wrt. decay axis.  
 * - "decAxisDeltaR": Geometric separation $\Delta R = \sqrt{\Delta\eta^2 + \Delta\phi^2}$ wrt. decay axis. 
 * - "openingAngle": Angle between @p d1 and @p d2 in the parent's rest frame.
 * - "openingAngleDecAxis": The opening angle between child @p d1 (in the parent's rest frame) 
 *   and child @p d2 (before FSR, in the lab frame).
 * - "openingAngleDeadCone": Same as "openingAngle", but the result is normalised to units 
 *   of the radiation deadcone ($2m/M$). Calculated in the parent's rest frame.
 * - "openingAngleDecAxisDeadCone": Same as "openingAngleDecAxis", but the result is 
 *   normalised to units of the radiation deadcone ($2m/M$).
 *
 */
class VariableFactory {
  public:
    /// Alias for filter function
    using FilterFunc = std::function<bool( const EvtParticle* )>;

    /**
     * @brief Initialises the factory and registers all calculators.
     * @param config Reference to configuration for thresholds (FSR cuts, etc.).
     */
    VariableFactory( const TestConfig& config, FilterFunc filterFunction );

    /**
     * @brief Main entry point: parses variable name and executes calculation.
     * @param parent The decaying parent particle.
     * @param varName String key (e.g., "mass", "cosTheta").
     * @param d1 Index of the first daughter (1-based).
     * @param d2 Index of the second daughter (optional 1-based).
     * @return The calculated value or quiet NaN if the variable/indices are invalid.
     */
    double getValue( const EvtParticle* parent, const std::string& varName,
                     const int d1, const int d2 ) const;

  private:
    /** @name Internal Engines */
    ///@{

    /** @brief Resolves particles and kinematics from indices, 
     * including logic to handle _daugX suffixes in histogram names 
     * and daughter selection */
    VariableContext createContext( const EvtParticle* parent,
                                   const std::string& varName, const int d1,
                                   const int d2 ) const;

    /// Type definition for the lambda
    using VarCalculator = std::function<double( const VariableContext& )>;

    /** @brief Registration function that builds the map of variables
     * before the factory is instantiated. */
    std::unordered_map<std::string, VarCalculator> createCalculators();
    ///@}

    /// The test configuration: reference needed to obtain
    /// thresholds for some variable calculations
    const TestConfig& m_config;

    /// Filter for calculation of decay chain weight
    const FilterFunc m_filterFunction;

    /// The map containing the definitions of the variables for validation
    const std::unordered_map<std::string, VarCalculator> m_calculators;
};

#endif
