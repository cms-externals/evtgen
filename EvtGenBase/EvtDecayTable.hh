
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

#ifndef EVTDECAYTABLE_HH
#define EVTDECAYTABLE_HH

#include "EvtGenBase/EvtDecayBase.hh"
#include "EvtGenBase/EvtParticleDecayList.hh"

#include <vector>

class EvtId;

// Description: Class to read in and handle the decays available
//              to EvtGen for each particle, and the model to be
//              used for each one.

class EvtDecayTable {
  public:
    static EvtDecayTable& getInstance();

    std::size_t getNMode( const std::size_t ipar,
                          const std::size_t tableIndex = 0 ) const;

    EvtDecayBase* getDecay( const std::size_t ipar, const std::size_t imode,
                            const std::size_t tableIndex = 0 );

    void readDecayFileArray( const std::vector<std::string>& dec_names,
                             const bool verbose = true );
    void readDecayFile( const std::string& dec_name, const bool verbose = true,
                        const std::size_t tableIndex = 0 );
    void readXMLDecayFileArray( const std::vector<std::string>& dec_names,
                                const bool verbose = true );
    void readXMLDecayFile( const std::string& dec_name, const bool verbose = true,
                           const std::size_t tableIndex = 0 );

    /**
     * Returns the number of decay tables stored in the vector. 
     */
    std::size_t getNDecayTables() const { return m_decayTables.size(); };

    bool stringToBoolean( const std::string& valStr ) const;
    void checkParticle( const std::string& particle ) const;

    int findChannel( const EvtId parent, const std::string& model,
                     const std::size_t ndaug, const EvtId* daugs,
                     const std::size_t narg, const std::string* args,
                     const std::size_t tableIndex = 0 ) const;

    int inChannelList( const EvtId parent, const std::size_t ndaug,
                       const EvtId* daugs,
                       const std::size_t tableIndex = 0 ) const;

    EvtDecayBase* getDecayFunc( EvtParticle* particle,
                                const std::size_t tableIndex = 0 );

    void printSummary( const std::size_t tableIndex = 0 ) const;

    void checkConj() const;

    const std::vector<EvtParticleDecayList>& getDecayTable(
        const std::size_t tableIndex = 0 ) const
    {
        return m_decayTables[tableIndex];
    }

    EvtDecayBase* findDecayModel( const std::size_t aliasInt,
                                  const std::size_t modeInt,
                                  const std::size_t tableIndex = 0 );
    EvtDecayBase* findDecayModel( const EvtId id, const std::size_t modeInt,
                                  const std::size_t tableIndex = 0 );

    bool hasPythia( const std::size_t aliasInt,
                    const std::size_t tableIndex = 0 ) const;
    bool hasPythia( const EvtId id, const std::size_t tableIndex = 0 ) const;

    std::size_t getNModes( const std::size_t aliasInt,
                           const std::size_t tableIndex = 0 ) const;
    std::size_t getNModes( const EvtId id,
                           const std::size_t tableIndex = 0 ) const;

    std::vector<std::string> splitString( const std::string& theString,
                                          const std::string& splitter ) const;

  private:
    EvtDecayTable() = default;
    EvtDecayTable( const EvtDecayTable& ) = delete;
    EvtDecayTable( EvtDecayTable&& ) = delete;
    EvtDecayTable& operator=( const EvtDecayTable& ) = delete;
    EvtDecayTable& operator=( EvtDecayTable&& ) = delete;
    ~EvtDecayTable() = default;

    std::vector<std::vector<EvtParticleDecayList>> m_decayTables;
};

#endif
