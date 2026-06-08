#include "EvtGenBase/EvtDecayHash.hh"

#include "EvtGenBase/EvtDecayBase.hh"
#include "EvtGenBase/EvtPDL.hh"

#include <algorithm>
#include <sstream>

std::string EvtDecayHash::createHash( const EvtId& parentID,
                                      const std::vector<EvtId>& daughterIDs,
                                      const EvtDecayBase* decayModel )
{
    std::ostringstream hashStream;

    // Parent PDG
    hashStream << EvtPDL::getStdHep( parentID ) << ":";

    const std::string modelName = decayModel->getModelName();

    // Determine if ordering matters (PYTHIA/TAUOLA are topology-sensitive)
    const bool isExternalModel =
        ( modelName.find( "PYTHIA" ) != std::string::npos ||
          modelName.find( "TAUOLA" ) != std::string::npos );

    if ( isExternalModel ) {
        bool first = true;
        for ( const auto& id : daughterIDs ) {
            if ( !first ) {
                hashStream << ",";
            }
            hashStream << EvtPDL::getStdHep( id );
            first = false;
        }

        // Append model name and parameters to distinguish physics configurations
        hashStream << ", " << modelName;

        const std::size_t nArgs = decayModel->getNArg();
        for ( std::size_t i = 0; i < nArgs; ++i ) {
            hashStream << " " << decayModel->getArgStr( i );
        }

    } else {
        // Order-independent hash for native models
        std::vector<int> sortedPDG;
        sortedPDG.reserve( daughterIDs.size() );

        std::transform( daughterIDs.begin(), daughterIDs.end(),
                        std::back_inserter( sortedPDG ),
                        []( const EvtId& id )
                        { return EvtPDL::getStdHep( id ); } );

        std::sort( sortedPDG.begin(), sortedPDG.end() );

        bool first = true;
        for ( int pdg : sortedPDG ) {
            if ( !first ) {
                hashStream << ",";
            }
            hashStream << pdg;
            first = false;
        }
    }

    return hashStream.str();
}

void EvtDecayHash::storeDecayIndices( const std::string& hash,
                                      const std::size_t tableIndex,
                                      const std::size_t decayIndex )
{
    auto& entries = m_hashToDecay[hash];

    // Check if we already have an entry for this exact tableIndex
    for ( const auto& [tableId, modeId] : entries ) {
        if ( tableId == tableIndex ) {
            // This is a collision within the same table!
            EvtGenReport( EVTGEN_WARNING, "EvtGen" )
                << "EvtDecayHash: Duplicate physics identity found in table "
                << tableIndex << " for hash: " << hash
                << ". This may lead to ambiguous reweighting in the future."
                << ". Currently, the branching fractions associated with the same hash "
                << "will be added for the decay weight calculation."
                << std::endl;
        }
    }

    entries.emplace_back( tableIndex, decayIndex );
}

std::vector<std::pair<std::size_t, std::size_t>> EvtDecayHash::getDecayIndices(
    const std::string& hash ) const
{
    const auto hashIt = m_hashToDecay.find( hash );

    // If the hash is found, return all the (tableIndex, decayIndex) pairs
    // associated with the it. Otherwise, return an empy list.
    if ( hashIt != m_hashToDecay.end() ) {
        return hashIt->second;
    } else {
        return {};
    }
}
