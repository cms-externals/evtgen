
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

#ifndef EVTPARTICLE_HH
#define EVTPARTICLE_HH

/// @addtogroup EvtGenBase
/// @{

#include "EvtGenBase/EvtId.hh"
#include "EvtGenBase/EvtSpinDensity.hh"
#include "EvtGenBase/EvtSpinType.hh"
#include "EvtGenBase/EvtVector4R.hh"

#include <cassert>
#include <functional>
#include <map>
#include <string>
#include <vector>

class EvtDiracSpinor;
class EvtVector4C;
class EvtTensor4C;
class EvtStdHep;
class EvtSecondary;
class EvtRaritaSchwinger;

/**
 * Maximum number of daughters a particle can have.
 */
const int MAX_DAUG = 100;
/**
 * Maximum depth of the decay tree used when printing.
 */
const int MAX_LEVEL = 10;
/**
 * Maximum number of phase-space attempts before giving up.
 */
const int MAX_TRIES = 10000;

/**
 * @class EvtParticle
 * @brief Abstract base class representing a particle in an EvtGen decay tree.
 *
 * @details Particles form a tree: each node stores a pointer to its parent and up to
 * MAX_DAUG (100) daughter pointers. The 4-momentum @c m_p is stored in the
 * **parent rest frame**; the lab-frame momentum can be obtained with
 * getP4Lab(). Before final-state radiation (FSR) the original 4-momentum is
 * also kept in @c m_pBeforeFSR.
 *
 * Spin states are defined in derived classes in basis where spin has
 * defined values along z-direction.
 *
 * Spin correlations are propagated via the forward spin density matrix
 * @c m_rhoForward (set by the production process) and the backward matrix
 * @c m_rhoBackward (set after the decay amplitude has been evaluated).
 *
 * The proper lifetime @c m_t is stored in the parent rest frame in natural
 * units (@f$c\tau@f$). Lifetime generation can be suppressed with
 * noLifeTime().
 *
 * Two pure-virtual methods must be implemented by every concrete subclass:
 * - init() — initialise kinematics and wave-function objects
 * - rotateToHelicityBasis() — return the rotation matrix to the helicity basis
 *
 * @note The class is **non-copyable**: copying and copy-assignment are deleted.
 */
class EvtParticle {
  public:
    /**
     * Default constructor — initialises all data members to safe defaults.
     */
    EvtParticle();

    /**
     * Copy constructor — deleted; EvtParticle is non-copyable.
     */
    EvtParticle( const EvtParticle& ) = delete;

    /**
     * Copy-assignment operator — deleted; EvtParticle is non-copyable.
     */
    EvtParticle& operator=( const EvtParticle& ) = delete;

    /**
     * Destructor — recursively deletes all daughters.
     */
    virtual ~EvtParticle();

    /**
     * Return polarisation vector in the parent rest frame.
     *
     * @param i  Spin state index (0-based).
     */
    virtual EvtVector4C epsParent( int i ) const;

    /**
     * Return polarisation vector in the particle's own rest frame.
     *
     * @param i  Spin state index (0-based).
     */
    virtual EvtVector4C eps( int i ) const;

    /**
     * Return transverse polarisation vector in the parent rest frame (photon).
     *
     * @param i  Spin state index (0 or 1).
     */
    virtual EvtVector4C epsParentPhoton( int i ) const;

    /**
     * Return transverse polarisation vector in the photon's own frame.
     *
     * @param i  Spin state index (0 or 1).
     */
    virtual EvtVector4C epsPhoton( int i ) const;

    /**
     * Return Dirac spinor in the parent rest frame (Dirac particle).
     *
     * @param i  Spin state index (0 or 1).
     */
    virtual EvtDiracSpinor spParent( int i ) const;

    /**
     * Return Dirac spinor in the particle's own rest frame.
     *
     * @param i  Spin state index (0 or 1).
     */
    virtual EvtDiracSpinor sp( int i ) const;

    /**
     * Return neutrino spinor in the parent rest frame.
     */
    virtual EvtDiracSpinor spParentNeutrino() const;

    /**
     * Return neutrino spinor in the particle's own rest frame.
     */
    virtual EvtDiracSpinor spNeutrino() const;

    /**
     * Return polarisation tensor in the parent rest frame (spin-2).
     *
     * @param i  Spin state index (0–4).
     */
    virtual EvtTensor4C epsTensorParent( int i ) const;

    /**
     * Return polarisation tensor in the particle's own rest frame (spin-2).
     *
     * @param i  Spin state index (0–4).
     */
    virtual EvtTensor4C epsTensor( int i ) const;

    /**
     * Return Rarita-Schwinger spinor in the parent rest frame.
     *
     * @param i  Spin state index (0–3).
     */
    virtual EvtRaritaSchwinger spRSParent( int i ) const;

    /**
     * Return Rarita-Schwinger spinor in the particle's own rest frame.
     *
     * @param i  Spin state index (0–3).
     */
    virtual EvtRaritaSchwinger spRS( int i ) const;

    /**
     * [Pure virtual] Initialise the particle with identity and 4-momentum.
     *
     * @param part_n  EvtGen particle identity.
     * @param p4      4-momentum in the parent rest frame.
     */
    virtual void init( EvtId part_n, const EvtVector4R& p4 ) = 0;

    /**
     * Append @p node as the next daughter of this particle.
     *
     * @param node  Pointer to the daughter particle to add.
     */
    void addDaug( EvtParticle* node );

    /**
     * Decay this particle: select a channel and fill daughters.
     */
    void decay();

    /**
     * Delete the entire decay tree below (and including) this particle.
     */
    void deleteTree();
    /**
     * Delete all daughters of this particle.
     *
     * @param keepChannel  If @c true, preserve the selected decay channel index.
     */
    void deleteDaughters( bool keepChannel = false );

    /**
     * Set the selected decay channel index (internal use only).
     *
     * @param i  Channel index.
     */
    void setChannel( int i );

    /**
     * Create daughter particles from an array of EvtIds and attach them.
     *
     * Momentum is left uninitialised — this only creates the particle objects.
     * @param ndaug  Number of daughters to create.
     * @param id     Array of EvtId values, one per daughter.
     */
    void makeDaughters( size_t ndaug, const EvtId* id );

    /**
     * Create daughter particles from a vector of EvtIds and attach them.
     *
     * Momentum is left uninitialised — this only creates the particle objects.
     * @param ndaug     Number of daughters to create.
     * @param idVector  Vector of EvtId values, one per daughter.
     */
    void makeDaughters( size_t ndaug, const std::vector<EvtId> idVector );

    /**
     * Create daughters and assign phase-space momenta.
     *
     * Like makeDaughters() but also generates momenta according to
     * phase space; returns the weight of the generated configuration.
     * @param numdaughter      Number of daughters.
     * @param daughters        Array of daughter EvtIds.
     * @param forceResetMasses If @c true, reset masses before generation.
     * @param poleSize         Width of any Breit-Wigner pole (negative = off).
     * @param whichTwo1        Index of first pair for Dalitz integration.
     * @param whichTwo2        Index of second pair for Dalitz integration.
     */
    double initializePhaseSpace( size_t numdaughter, const EvtId* daughters,
                                 bool forceResetMasses = false,
                                 double poleSize = -1., int whichTwo1 = 0,
                                 int whichTwo2 = 1 );

    /**
     * Return a mutable pointer to the i-th daughter.
     *
     * @param i  Zero-based daughter index.
     */
    EvtParticle* getDaug( const int i ) { return m_daug[i]; }

    /**
     * Return a const pointer to the i-th daughter.
     *
     * @param i  Zero-based daughter index.
     */
    const EvtParticle* getDaug( const int i ) const { return m_daug[i]; }

    /**
     * Return the next particle in a depth-first traversal of the tree.
     *
     * @param rootOfTree  Subtree root; pass @c nullptr to iterate the whole tree.
     */
    EvtParticle* nextIter( EvtParticle* rootOfTree = nullptr );

    /**
     * Fill an EvtStdHep record including secondary vertex information.
     *
     * @param stdhep            StdHep record to populate.
     * @param secondary         Secondary vertex record to populate.
     * @param stable_parent_ihep  Array of stable-parent StdHep indices.
     */
    void makeStdHep( EvtStdHep& stdhep, EvtSecondary& secondary,
                     EvtId* stable_parent_ihep );
    /**
     * Fill an EvtStdHep record (no secondary vertex information).
     *
     * @param stdhep  StdHep record to populate.
     */
    void makeStdHep( EvtStdHep& stdhep );

    /**
     * Return the 4-momentum in the lab frame (frame of the decay-tree root).
     */
    EvtVector4R getP4Lab() const;

    /**
     * Return the pre-FSR 4-momentum boosted to the lab frame.
     */
    EvtVector4R getP4LabBeforeFSR() const;

    /**
     * Return the 4-momentum in the particle's own rest frame: @f$(m,0,0,0)@f$.
     */
    EvtVector4R getP4Restframe() const;

    /**
     * Return the 4-position of the particle in the lab frame.
     */
    EvtVector4R get4Pos() const;

    /**
     * Return a pointer to the parent particle (nullptr for the root).
     */
    EvtParticle* getParent() const;

    /**
     * Set the idaug-th daughter pointer directly (low-level).
     *
     * @param idaug    Daughter slot index.
     * @param partptr  Pointer to the daughter particle.
     */
    void insertDaugPtr( int idaug, EvtParticle* partptr )
    {
        m_daug[idaug] = partptr;
        partptr->m_parent = this;
    }
    /**
     * Return the invariant mass of this particle.
     */
    double mass() const;

    /**
     * Return the first-or-not flag (internal use).
     */
    int firstornot() const;
    /**
     * Mark this as a first-decay attempt.
     */
    void setFirstOrNot();
    /**
     * Reset the first-or-not flag.
     */
    void resetFirstOrNot();

    /**
     * Return the EvtGen particle identity.
     */
    EvtId getId() const;

    /**
     * Return the PDG Monte Carlo particle ID.
     */
    int getPDGId() const;

    /**
     * Return the spin type of this particle.
     */
    EvtSpinType::spintype getSpinType() const;

    /**
     * Return the number of spin states (2s+1, or 1 for neutrinos and 2 for photons).
     */
    int getSpinStates() const;

    /**
     * Return the 4-momentum in the parent rest frame.
     */
    const EvtVector4R& getP4() const;

    /**
     * @brief Retrieves the decay weight for a specific decay table entry.
     * 
     * This weight corresponds to the branching fraction or probability assigned 
     * to the particle's decay channel within a specific context (e.g., a .dec file 
     * or a specific signal model).
     * @param tableIndex The index of the weight in the internal weight vector. 
     * Defaults to 0 for the nominal decay table.
     * @return The weight as a double.
     * @throw std::out_of_range If the tableIndex exceeds the size of m_decayWeights.
     */
    double getDecayWeight( const std::size_t tableIndex = 0 ) const
    {
        return m_decayWeights.at( tableIndex );
    }

    /**
     * @brief Calculates the cumulative weight of a decay chain.
     *
     * This function recursively traverses the decay tree starting from the current 
     * particle. It multiplies the individual decay weights stored in the 
     * branching fraction table (at index @p tableIndex).
     *
     * @param tableIndex The index of the decay table
     * @param decayFiltFn A filter function that returns true if a specific
     * particle's decay weight should be included in the product.
     * @return The total weight of the decay chain (product of branching fractions).
     */
    double getDecayChainWeight(
        const std::size_t tableIndex,
        const std::function<bool( const EvtParticle* )>& decayFiltFn ) const;

    /**
     * @brief Calculates the full cumulative weight of a decay chain without filtering.
     *
     * A convenience function that includes every decay in the tree.
     * @param tableIndex The index of the decay table.
     * @return The total product of branching fractions for the entire tree.
     */
    double getDecayChainWeight( const std::size_t tableIndex ) const;

    /**
    * @brief Sets the 4momentum in the parents restframe; also resets the pre-FSR momentum.
    * @param p4 New 4-momentum.
    */
    void setP4( const EvtVector4R& p4 )
    {
        m_p = p4;
        m_pBeforeFSR = p4;
    }

    /**
     * Set the 4-momentum after FSR without resetting the pre-FSR momentum.
     *
     * @param p4  Post-FSR 4-momentum.
     */
    void setP4WithFSR( const EvtVector4R& p4 ) { m_p = p4; }

    /**
     * Zero the pre-FSR 4-momentum record.
     */
    void setFSRP4toZero() { m_pBeforeFSR.set( 0.0, 0.0, 0.0, 0.0 ); }

    /**
     * Return the selected decay channel index (-10 if uninitialised).
     */
    int getChannel() const;

    /**
     * Return the number of daughters.
     */
    size_t getNDaug() const;
    /**
     * Reset the daughter count to zero (does not delete daughter objects).
     */
    void resetNDaug()
    {
        m_ndaug = 0;
        return;
    }

    /**
     * Print the decay tree rooted at this particle to stdout.
     */
    void printTree() const;

    /**
     * Recursive helper for printTree().
     *
     * @param level  Current depth in the tree.
     */
    void printTreeRec( unsigned int level ) const;

    /**
     * Return a string representation of the decay tree.
     */
    std::string treeStr() const;
    /**
     * Recursive helper for treeStr().
     *
     * @param level  Current depth in the tree.
     */
    std::string treeStrRec( unsigned int level ) const;

    /**
     * Print a one-line summary of this particle to stdout.
     */
    void printParticle() const;

    /**
     * Set the proper decay time explicitly (parent rest frame, natural units).
     *
     * @param tau  Decay time value.
     */
    void setLifetime( double tau );

    /**
     * Generate and set a decay time by sampling a pure exponential distribution.
     */
    void setLifetime();

    /**
     * Return the proper decay time in the parent rest frame.
     */
    double getLifetime() const;

    /**
     * Set a diagonal (unpolarised) forward spin density matrix.
     */
    void setDiagonalSpinDensity();

    /**
     * Set the forward spin density matrix appropriate for @f$e^+e^- \to V@f$.
     */
    void setVectorSpinDensity();

    /**
     * Set the forward spin density matrix.
     *
     * @param rho  New forward spin density matrix.
     */
    void setSpinDensityForward( const EvtSpinDensity& rho )
    {
        m_rhoForward = rho;
    }

    /**
     * Set the forward spin density matrix from a helicity-basis matrix.
     *
     * @param rho  Spin density matrix in the helicity basis.
     */
    void setSpinDensityForwardHelicityBasis( const EvtSpinDensity& rho );
    /**
     * Set the forward spin density matrix from a helicity-basis matrix with Euler rotation.
     *
     * @param rho    Spin density matrix in the helicity basis.
     * @param alpha  First Euler angle (radians).
     * @param beta   Second Euler angle (radians).
     * @param gamma  Third Euler angle (radians).
     */
    void setSpinDensityForwardHelicityBasis( const EvtSpinDensity& rho,
                                             double alpha, double beta,
                                             double gamma );

    /**
     * [Pure virtual] Return the rotation matrix from the canonical basis to the helicity basis.
     *
     * The returned EvtSpinDensity object is used as a plain matrix.
     * Must be implemented by each concrete subclass.
     */
    virtual EvtSpinDensity rotateToHelicityBasis() const = 0;
    /**
     * [Pure virtual] Return the rotation matrix to the helicity basis with Euler rotation.
     *
     * @param alpha  First Euler angle (radians).
     * @param beta   Second Euler angle (radians).
     * @param gamma  Third Euler angle (radians).
     */
    virtual EvtSpinDensity rotateToHelicityBasis( double alpha, double beta,
                                                  double gamma ) const = 0;

    /**
     * Return the forward spin density matrix.
     */
    EvtSpinDensity getSpinDensityForward() { return m_rhoForward; }

    /**
     * Set the backward spin density matrix.
     *
     * @param rho  New backward spin density matrix.
     */
    void setSpinDensityBackward( const EvtSpinDensity& rho )
    {
        m_rhoBackward = rho;
    }

    /**
     * Return the backward spin density matrix.
     */
    EvtSpinDensity getSpinDensityBackward() { return m_rhoBackward; }

    /**
     * Suppress lifetime generation (no random numbers are drawn for decay time).
     */
    void noLifeTime() { m_genlifetime = false; }

    /**
     * Override the particle identity.
     *
     * @param id  New EvtId to assign.
     */
    void setId( EvtId id ) { m_id = id; }
    /**
     * Initialise the decay: select a channel and set up daughters.
     *
     * @param useMinMass  If @c true, use minimum-mass daughters.
     */
    void initDecay( bool useMinMass = false );
    /**
     * Generate masses for all particles in the decay tree.
     *
     * @return @c true if a valid mass configuration was found.
     */
    bool generateMassTree();

    /**
     * Compute the probability of the current mass configuration.
     */
    double compMassProb();

    /**
     * Set the particle mass, replacing any existing 4-vector with @f$(m,0,0,0)@f$.
     *
     * @param m  New invariant mass.
     */
    void setMass( double m ) { m_p = EvtVector4R( m, 0.0, 0.0, 0.0 ); }

    //void setMixed() {m_mix=true;}
    //void setUnMixed() {m_mix=false;}
    //bool getMixed() {return m_mix;}

    //void takeCConj() {EvtGenReport(EVTGEN_INFO,"EvtGen") << "should take conj\n";}

    /**
     * Return @c true once initDecay() has been called (particle has a mass).
     */
    bool isInitialized() { return m_isInit; }
    /**
     * Return @c true if the 4-momentum has been set.
     */
    bool hasValidP4() { return m_validP4; }
    /**
     * Return @c true if decay() has been called on this particle.
     */
    bool isDecayed() { return m_isDecayed; }

    /**
     * Return a pointer to the prob/probMax ratio (scalar particles only).
     *
     * Returns @c nullptr for non-scalar particles or before decay.
     */
    const double* decayProb() const { return m_decayProb; }
    /**
     * Store the decay probability ratio (prob/probMax).
     *
     * @param p  The prob/probMax value to store.
     */
    void setDecayProb( double p );

    /**
     * Return the name string of this particle from the EvtPDL table.
     */
    std::string getName() const;

    /**
     * Attach a named integer attribute to this particle.
     *
     * @param attName   Attribute name.
     * @param attValue  Integer value to store.
     */
    void setAttribute( std::string attName, int attValue )
    {
        m_intAttributes[attName] = attValue;
    }

    /**
     * Retrieve a named integer attribute (returns 0 if not set).
     *
     * @param attName  Attribute name.
     */
    int getAttribute( std::string attName ) const;

    /**
     * Attach a named double attribute to this particle.
     *
     * @param attName   Attribute name.
     * @param attValue  Double value to store.
     */
    void setAttributeDouble( std::string attName, double attValue )
    {
        m_dblAttributes[attName] = attValue;
    }

    /**
     * Retrieve a named double attribute (returns 0.0 if not set).
     *
     * @param attName  Attribute name.
     */
    double getAttributeDouble( std::string attName ) const;

    /**
     * @brief Sets the decay weight for a specific decay table entry.
     * 
     * This weight represents the branching fraction or relative probability 
     * assigned to this particle's decay channel in the context of a specific
     * simulation run.
     * @param decayWeight The numerical weight to assign (usually a branching fraction).
     * @param tableIndex The index of the decay table to update. Defaults to 0.
     * @note This function uses an @c assert to ensure the tableIndex is within 
     * the valid range of the internal weight container.
     */
    void setDecayWeight( const double decayWeight,
                         const std::size_t tableIndex = 0 )
    {
        assert( tableIndex < m_decayWeights.size() );
        m_decayWeights[tableIndex] = decayWeight;
    };

  protected:
    /**
     * Set 4-momentum from components; also resets the pre-FSR momentum.
     *
     * @param e   Energy component.
     * @param px  x-momentum component.
     * @param py  y-momentum component.
     * @param pz  z-momentum component.
     */
    void setp( double e, double px, double py, double pz )
    {
        m_p.set( e, px, py, pz );
        m_pBeforeFSR = m_p;
    }

    /**
     * Set 4-momentum from an EvtVector4R; also resets the pre-FSR momentum.
     *
     * @param p4  New 4-momentum.
     */
    void setp( const EvtVector4R& p4 )
    {
        m_p = p4;
        m_pBeforeFSR = m_p;
    }

    /**
     * Set the EvtId, asserting consistency with any previously assigned identity.
     *
     * @param particle_number  New EvtId to assign.
     */
    void setpart_num( EvtId particle_number )
    {
        assert( m_channel == -10 || m_id.getId() == particle_number.getId() ||
                m_id.getId() == -1 );
        m_id = particle_number;
    }
    /**
     * Flag indicating whether the 4-momentum has been set.
     */
    bool m_validP4;

    // A typedef to define the attribute (name, integer) map
    typedef std::map<std::string, int> EvtAttIntMap;
    EvtAttIntMap m_intAttributes;

    // A typedef to define the attribute (name, double) map
    typedef std::map<std::string, double> EvtAttDblMap;
    EvtAttDblMap m_dblAttributes;

  private:
    EvtParticle* m_daug[MAX_DAUG];    ///< Array of daughter pointers (up to MAX_DAUG).
    size_t m_ndaug;                   ///< Current number of daughters.
    EvtParticle* m_parent;    ///< Pointer to the parent particle; nullptr for the root.
    int m_channel;    ///< Selected decay channel index; -10 = uninitialised.
    int m_first;    ///< Flag used to track first vs.\ subsequent decay attempts.
    EvtId m_id;     ///< EvtGen particle identity.
    EvtVector4R m_p;             ///< 4-momentum in the parent rest frame.
    EvtVector4R m_pBeforeFSR;    ///< 4-momentum before FSR correction.
    double m_t;    ///< Proper lifetime in the parent rest frame (natural units).
    bool m_isInit;       ///< True once initDecay() has been called.
    bool m_isDecayed;    ///< True once decay() has been called.
    std::vector<double> m_decayWeights;    ///< Vector containing weights from alternative decay tables.

    //bool m_mix;

    EvtSpinDensity m_rhoForward;    ///< Forward spin density matrix (from production).
    EvtSpinDensity m_rhoBackward;    ///< Backward spin density matrix (from decay amplitude).

    void makeStdHepRec( int firstparent, int lastparent, EvtStdHep& stdhep,
                        EvtSecondary& secondary, EvtId* stable_parent_ihep );
    void makeStdHepRec( int firstparent, int lastparent, EvtStdHep& stdhep );

    bool m_genlifetime;    ///< @c true = generate lifetime randomly; @c false = suppress.

    double* m_decayProb;    ///< Heap-allocated prob/probMax; nullptr for non-scalar particles.
};

/// @}
#endif
