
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

#ifndef EVTPARTICLEDECAYLIST_HH
#define EVTPARTICLEDECAYLIST_HH

#include "EvtGenBase/EvtDecayHash.hh"
#include "EvtGenBase/EvtParticleDecay.hh"

#include <cassert>

typedef EvtParticleDecay* EvtParticleDecayPtr;

class EvtParticleDecayList {
  public:
    EvtParticleDecayList()
    {
        m_decaylist = nullptr;
        m_nmode = 0;
        m_rawbrfrsum = 0;
    }

    EvtParticleDecayList( const EvtParticleDecayList& o );

    ~EvtParticleDecayList();

    EvtParticleDecayList& operator=( const EvtParticleDecayList& o );

    std::size_t getNMode() const { return m_nmode; }

    void setNMode( const std::size_t nmode );

    EvtDecayBase* getDecayModel( EvtParticle* p );
    EvtDecayBase* getDecayModel( const std::size_t imode );

    EvtParticleDecay& getDecay( const std::size_t nchannel ) const;

    double getRawBrfrSum() const { return m_rawbrfrsum; }
    void setRawBrfrSum( const double rawbrfrsum ) { m_rawbrfrsum = rawbrfrsum; }

    /**
     * @brief Retrieves the individual branching fraction for a specific decay mode.
     * @details Because decay modes in @c EvtParticleDecayList are stored using
     * cumulative branching fractions (running sums), this function calculates
     * the discrete value for mode @p i by subtracting the cumulative sum of
     * mode @p i-1.
     * @param i The index of the decay mode (must be less than the total number of modes).
     * @return The non-cumulative branching fraction for the requested mode.
     * @note This function triggers an assertion if the index @p i is out of bounds.
     */
    double getBrfr( const std::size_t i ) const
    {
        assert( i < m_nmode );
        double br = getDecay( i ).getBrfrSum();
        if ( i != 0 ) {
            br -= getDecay( i - 1 ).getBrfrSum();
        }
        return br;
    }

    void makeChargeConj( const EvtParticleDecayList* conjDecayList );

    void removeDecay();

    void alocateDecay( const std::size_t nmode )
    {
        m_decaylist = new EvtParticleDecayPtr[nmode];
    }

    void removeMode( EvtDecayBase* decay );

    void addMode( EvtDecayBase* decay, const double brfr, const double massmin );
    void finalize();

    void printSummary() const;

    bool isJetSet() const;

    /**
     * @brief Registers a decay mode's unique hash within this decay list.
     * 
     * This allows the framework to map decay channels across different 
     * versions of the decay table by matching their physical properties 
     * (parent, children, and model) rather than their array index.
     * @param hash The unique string identifying the decay.
     * @param tableIndex The index of the decay table being processed.
     * @param decayIndex The position of this mode within the current list.
     */
    void storeDecayIndices( const std::string& hash, const std::size_t tableIndex,
                            const size_t decayIndex )
    {
        m_decayHash.storeDecayIndices( hash, tableIndex, decayIndex );
    }

    /**
     * @brief Retrieves all decay mode coordinates matching a specific physics hash.
     * @details Searches the internal hash map for the given physics identity. Since 
     * multiple decay models can describe the same process (with same initial and final state), 
     * this function returns a list of all matching instances.
     * @param hash The unique physics string identifying the parent and sorted daughters.
     * @return A vector of pairs where:
     * - @c first:  The index of the decay table.
     * - @c second: The index of the specific decay mode within that table.
     * Returns an empty vector if no match is found.
    */
    std::vector<std::pair<std::size_t, std::size_t>> getDecayIndices(
        const std::string& hash ) const
    {
        return m_decayHash.getDecayIndices( hash );
    }

  private:
    EvtParticleDecayPtr* m_decaylist;

    EvtDecayHash m_decayHash;

    double m_rawbrfrsum;
    std::size_t m_nmode;
};

#endif
