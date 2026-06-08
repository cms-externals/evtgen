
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

#ifndef VARIABLE_UTILS_HH
#define VARIABLE_UTILS_HH

#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtVector4R.hh"

#include <string>
#include <vector>

namespace EvtGenTest {
    /**
     * @namespace Utils
     * @brief A collection of standalone physics utilities and kinematic helpers.
     */
    namespace Utils {

        /** @name Particle Identification & Topology */
        ///@{

        /**
         * @enum ParticleGroup
         * @brief Classification of particles based on charge and flavor.
         * @details Maps directly to the internal identification logic used for 
         * kinematic calculations. Values are fixed to ensure backward compatibility.
         */
        enum class ParticleGroup : int
        {
            UNKNOWN = -1,
            LEPTON = 0,
            PHOTON = 1,
            CHARGEDPION = 2,
            NEUTRALPION = 3,
            CHARGEDKAON = 4,
            NEUTRALKAON = 5,
            CHARGEDDMESON = 6,
            NEUTRALDMESON = 7,
            LIGHTBARYON = 8,
            STRANGEBARYON = 9,
            OTHER = 10
        };

        /**

         * @enum CategoryType
         * @brief Logical aggregations of ParticleGroups for validation.
         * @details This is used to map user-facing strings (from JSON/Config) 
         * to internal logic without performing string comparisons in the event loop.
         */
        enum class CategoryType
        {
            UNKNOWN,         ///< Invalid or uninitialized category
            LEPTONPHOTON,    ///< Aggregates leptons and photons
            PION,            ///< Aggregates vharged and neutral Pions
            KAON,            ///< Aggregates charged and neutral Kaons
            DMESON,          ///< Aggregates charged and neutral D-Mesons
            BARYON,          ///< Aggregates light and Strange Baryons
            OTHER            ///< Catch-all for non-categorised particles
        };

        /**

         * @brief Parses a configuration string into a CategoryType enum.
         * @param particleType The string identifier (e.g., "Pion", "Baryon").
         * @return The corresponding CategoryType.
         */
        CategoryType stringToCategory( const std::string& particleType );

        /**

         * @brief Identifies the specific functional group for a given PDG ID.
         * @param PDGId The PDG code of the particle.
         * @return The specific ParticleGroup enum.
         */
        ParticleGroup getPartGroup( const int PDGId );

        /**

         * @brief Performs a type-safe check between a particle's group and a category.
         * @details Avoids string-comparison logic with a fast enum-based lookup.
         * @param group The specific group of the particle (e.g., CHARGEDPION).
         * @param particleType The string identifier (e.g., "Pion", "Baryon").
         * @return True if the group belongs to the requested category.
         */
        bool isPartType( const ParticleGroup group,
                         const std::string& particleType );

        /**

         * @brief Navigates the decay tree to retrieve a specific grandchild.
         * Useful for complex chains like Di-Tau helicity studies.
         */
        const EvtParticle* getGrandChild( const EvtParticle* parent,
                                          const int daugIdx, const int gDaugIdx );
        ///@}

        /** @name Final-State Radiation (FSR) analysis */
        ///@{

        /**

         * @brief Identifies the charged child intended to serve as the FSR reference axis. 
         * @note Follows the convention: if parent is neutral, prefers negative child; 
         * otherwise, prefers child with the same charge as the parent.
         */
        int findChargedChildWithMaxE( const EvtParticle* parent );

        /** @brief Validates if FSR photons in the decay tree pass the energy and angular separation cuts. */
        bool inFiducialFSRregion( const EvtParticle* parent,
                                  const double energyCutOff,
                                  const double deltaRCutOff );

        /**

         * @brief Functional wrapper to perform an action on every FSR photon passing cuts.
         * @param action A lambda or function object: `bool(const EvtParticle*)`.
         */
        template <typename F>
        void forEachFSR( const EvtParticle* parent, const double energyCutOff,
                         const double deltaRCutOff, F action );

        /** @brief Returns the count of FSR photons within the fiducial volume. */
        std::size_t countFSRphotons( const EvtParticle* parent,
                                     const double energyCutOff = 0.0,
                                     const double deltaRCutOff = 0.0 );

        /// Total energy of all FSR photons passing cuts.
        double sumFSRenergy( const EvtParticle* parent,
                             const double energyCutOff = 0.0,
                             const double deltaRCutOff = 0.0 );

        /// Energy of the softest FSR photon passing cuts.
        double minFSRenergy( const EvtParticle* parent,
                             const double energyCutOff = 0.0,
                             const double deltaRCutOff = 0.0 );

        /// Energy of the hardest FSR photon passing cuts.
        double maxFSRenergy( const EvtParticle* parent,
                             const double energyCutOff = 0.0,
                             const double deltaRCutOff = 0.0 );

        ///@}

        /** @name Angular & Kinematic variables */
        ///@{

        /**
         * @brief Calculates the pseudorapidity $\eta$.
         * * @details Defines the spatial direction of a child relative to 
	 * the beam axis (z).
         * \f[ \eta = \frac{1}{2} \ln \left( \frac{|\vec{p}| + p_z}{|\vec{p}| - p_z} \right) \f]
         * * @param p4 The 4-momentum of the child.
         * @note Returns infinity if the particle is perfectly 
         * collinear with the z-axis.
         */
        double pseudoRapidity( const EvtVector4R& p4mom );

        /** @brief Calculates the azimuthal angle ($\phi$) using the Y, X convention. */
        double phi( const EvtVector4R& p4mom );

        /**
         * @brief Normalises an angle to the interval [-pi, pi).
         * @param x The input angle in radians.
         */
        double phi_mpi_pi( const double x );

        /**

         * @brief Calculates the standard geometric separation $\Delta R$.
         * * Defined as $\Delta R = \sqrt{\Delta\eta^2 + \Delta\phi^2}$, where $\phi$ is 
         * correctly wrapped in the range $[-\pi, \pi]$.
         * * @param p1 First 4-momentum.
         * @param p2 Second 4-momentum.
         * @return The Euclidean distance in $\eta-\phi$ space.
         */
        double deltaREtaPhi( const EvtVector4R& p1, const EvtVector4R& p2 );

        /**

         * @brief Calculates $\Delta R$ mapped to the forward hemisphere.
         * * If the azimuthal separation $\Delta\phi$ between the two vectors is greater 
         * than $\pi/2$, the second vector is reflected through the origin before 
         * calculating $\Delta R$. 
         * * This is typically used in FSR studies to measure photon separation relative 
         * to a specific radiation axis regardless of back-to-back orientations.
         * * @param p1 The reference axis 4-momentum.
         * @param p2 The photon 4-momentum.
         * @return The mapped $\Delta R$ value.
         */
        double photonDeltaREtaPhi( const EvtVector4R& p1, const EvtVector4R& p2 );

        /** @brief Returns $\cos\theta$ between the spatial components of two 4-vectors. */
        double getCosTheta( const EvtVector4R& p1, const EvtVector4R& p2 );

        /** @brief Returns $\arccos$ in degrees, clamped to $[-1, 1]$ to prevent NaNs. */
        double safeACosInDegrees( const double cosValue );

        /**

         * @brief Calculates the opening angle between two 4-vectors.
         * * If @p deadCone is set to `true`, the result is normalized to the "dead cone" 
         * radiation unit: $\theta_{norm} = \frac{\theta}{2m/M}$.
         * * @param p1      The first 4-vector (typically the emitted photon).
         * @param p2        The second 4-vector (typically a child).
         * @param pParent   The 4-momentum of the parent particle to retrieve the mass $M$.
         * @param deadCone If true, returns the angle in units of $2m/M$; 
         * if false, returns the raw angle in Degrees.
         * * @note The mass $m$ is the invariant mass of @p p2, while $M$ is the invariant mass of @p pParent.
	 * If @p p2 is provided before FSR, it corresponds to the decay axis for a 2-body decay.
         */
        double getOpeningAngle( const EvtVector4R& p1, const EvtVector4R& p2,
                                const EvtVector4R& pParent, const bool deadCone );

        ///@}

        /** @name 4-Momentum and lifetime math */
        ///@{

        /**

         * @brief High-performance squared 3-magnitude $|\vec{v}|^2$.
        * Avoids the square root associated with standard d3mag() calls.
        */
        inline double d3mag2( const EvtVector4R& v )
        {
            return v.get( 1 ) * v.get( 1 ) + v.get( 2 ) * v.get( 2 ) +
                   v.get( 3 ) * v.get( 3 );
        }

        /** @brief Returns the energy ratio $E_1/E_2$ for the input particles in the lab frame. */
        inline double getERatio( const EvtParticle* part1,
                                 const EvtParticle* part2 )
        {
            if ( !part1 || !part2 || part2->getP4Lab().get( 0 ) <= 1e-10 )
                return std::numeric_limits<double>::quiet_NaN();
            return part1->getP4Lab().get( 0 ) / part2->getP4Lab().get( 0 );
        }

        /** @brief Returns lifetime of the particle in ps. */
        inline double getLifetimePS( const EvtParticle* p )
        {
            return ( p != nullptr )
                     ? ( p->getLifetime() * EvtConst::mmToPicoSeconds )
                     : std::numeric_limits<double>::quiet_NaN();
        };

        ///@}

        /** @name Dalitz & Specialized Resonance Variables */
        ///@{

        /**
         * @brief Calculates the transformed mass $m'$ for the Square Dalitz Plot.
         * * Maps the invariant mass $m_{12}$ into the range $[0, 1]$ using the transformation:
         * \f[ m' = \frac{1}{\pi} \arccos\left( 2 \frac{m_{12} - m_{12}^{min}}{m_{12}^{max} - m_{12}^{min}} - 1 \right) \f]
         * where $m_{12}^{min} = m_1 + m_2$ and $m_{12}^{max} = M - m_3$.
         * * @param p1   4-momentum of the first child.
         * @param p2   4-momentum of the second child ($m_{12}$ partner).
         * @param p3   4-momentum of the third child (bachelor).
         * @param pParent 4-momentum of the parent particle (used for dynamic mass $M$).
         * * @note This uses the invariant mass of the parent calculated from its 4-momentum to ensure 
         * the variable is strictly bounded within $[0, 1]$ for off-shell decays.
         */
        double mPrimeDalitz( const EvtVector4R& p1, const EvtVector4R& p2,
                             const EvtVector4R& p3, const EvtVector4R& pParent );

        /**
         * @brief Calculates the transformed helicity angle $\theta'$ for the Square Dalitz Plot.
         * * Maps the helicity angle $\theta_{12}$ (angle between $p_1$ and $p_3$ in the $m_{12}$ rest frame) 
         * into the range $[0, 1]$ via:
         * \f[ \theta' = \frac{1}{\pi} \theta_{12} = \frac{1}{\pi} \arccos(\cos\theta_{12}) \f]
         * * @param p1   4-momentum of the first child.
         * @param p2   4-momentum of the second child.
         * @param p3   4-momentum of the third child.
         * @param pParent 4-momentum of the parent particle.
         * * @note Like @ref mPrimeDalitz, this uses the parent mass calculated from its 4-momentum.
         */
        double thetaPrimeDalitz( const EvtVector4R& p1, const EvtVector4R& p2,
                                 const EvtVector4R& p3,
                                 const EvtVector4R& pParent );

        ///@}

        /**
        * @name Heavy Flavor Filters
        * These functions are used by the testing framework to calculate weights 
        * based on the flavor content of the decay products. */
        /// @{

        /**
        * @brief Checks if a particle is a hadron containing a specific quark flavor.
        *
        * Following the PDG numbering scheme, for hadrons (excluding ions and special particles),
        * the quark content is encoded in the digits.
        *
        * @param particle Pointer to the EvtParticle to check.
        * @param flavor The PDG flavor index (3 for strange, 4 for charm, 5 for bottom).
        * @return true if the particle is a hadron containing the specified flavor.
        */
        bool hasQuark( const EvtParticle* particle, const int flavor );

        /// @}

    }    // namespace Utils
}    // namespace EvtGenTest

#endif
