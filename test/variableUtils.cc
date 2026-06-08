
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

#include "variableUtils.hh"

#include "EvtGenBase/EvtKine.hh"
#include "EvtGenBase/EvtPDL.hh"
#include "EvtGenBase/EvtVector4R.hh"

#include <cmath>
#include <string>
#include <unordered_map>

namespace EvtGenTest::Utils {

    ParticleGroup getPartGroup( const int PDGId )
    {
        const int absPDGId = std::abs( PDGId );

        if ( absPDGId >= 11 && absPDGId <= 16 ) {
            return ParticleGroup::LEPTON;    // leptons
        } else if ( absPDGId == 22 ) {
            return ParticleGroup::PHOTON;    // photon
        } else if ( absPDGId == 211 ) {
            return ParticleGroup::CHARGEDPION;    // pi+-
        } else if ( absPDGId == 111 ) {
            return ParticleGroup::NEUTRALPION;    // pi0
        } else if ( absPDGId == 321 ) {
            return ParticleGroup::CHARGEDKAON;    // K+-
        } else if ( absPDGId == 311 || absPDGId == 130 || absPDGId == 310 ) {
            return ParticleGroup::NEUTRALKAON;    // K0
        } else if ( absPDGId == 411 ) {
            return ParticleGroup::CHARGEDDMESON;    // D+-
        } else if ( absPDGId == 421 ) {
            return ParticleGroup::NEUTRALDMESON;    // D0
        } else if ( absPDGId == 2212 || absPDGId == 2112 || absPDGId == 2224 ||
                    absPDGId == 2214 || absPDGId == 2114 || absPDGId == 1114 ) {
            return ParticleGroup::LIGHTBARYON;    // light baryons
        } else if ( absPDGId >= 3112 && absPDGId <= 3334 ) {
            return ParticleGroup::STRANGEBARYON;    // strange baryons
        } else if ( absPDGId != 0 ) {
            return ParticleGroup::OTHER;    // other particles
        }

        return ParticleGroup::UNKNOWN;
    }

    CategoryType stringToCategory( const std::string& particleType )
    {
        if ( particleType == "LeptonOrPhoton" )
            return CategoryType::LEPTONPHOTON;
        if ( particleType == "Pion" )
            return CategoryType::PION;
        if ( particleType == "Kaon" )
            return CategoryType::KAON;
        if ( particleType == "Dmeson" )
            return CategoryType::DMESON;
        if ( particleType == "Baryon" )
            return CategoryType::BARYON;
        if ( particleType == "Other" )
            return CategoryType::OTHER;
        return CategoryType::UNKNOWN;
    }

    bool isPartType( const ParticleGroup group, const std::string& particleType )
    {
        const auto targetCat = stringToCategory( particleType );

        switch ( group ) {
            case ParticleGroup::LEPTON:
            case ParticleGroup::PHOTON:
                return ( targetCat == CategoryType::LEPTONPHOTON );

            case ParticleGroup::CHARGEDPION:
            case ParticleGroup::NEUTRALPION:
                return ( targetCat == CategoryType::PION );

            case ParticleGroup::CHARGEDKAON:
            case ParticleGroup::NEUTRALKAON:
                return ( targetCat == CategoryType::KAON );

            case ParticleGroup::CHARGEDDMESON:
            case ParticleGroup::NEUTRALDMESON:
                return ( targetCat == CategoryType::DMESON );

            case ParticleGroup::LIGHTBARYON:
            case ParticleGroup::STRANGEBARYON:
                return ( targetCat == CategoryType::BARYON );

            case ParticleGroup::OTHER:
                return ( targetCat == CategoryType::OTHER );

            default:
                return false;
        }
    }

    const EvtParticle* getGrandChild( const EvtParticle* parent,
                                      const int daugIdx, const int gDaugIdx )
    {
        if ( !parent || daugIdx <= 0 || daugIdx > (int)parent->getNDaug() ) {
            return nullptr;
        }
        const EvtParticle* child = parent->getDaug( daugIdx - 1 );
        if ( !child || gDaugIdx <= 0 || gDaugIdx > (int)child->getNDaug() ) {
            return nullptr;
        }
        return child->getDaug( gDaugIdx - 1 );
    }

    int findChargedChildWithMaxE( const EvtParticle* parent )
    {
        /* This function returns the index of the charged child with the highest energy 
     * following the sign convention below. */

        double max_E = 0.0;
        double max_index = 0.0;

        const int parentCh3 = EvtPDL::chg3( parent->getId() );

        for ( int iDaug{ 0 }; iDaug < (int)parent->getNDaug(); iDaug++ ) {
            const EvtParticle* iChild = parent->getDaug( iDaug );
            const int dauCh3 = EvtPDL::chg3( iChild->getId() );
            const double daugE = iChild->getP4LabBeforeFSR().get( 0 );
            // Sign convention: take negative child if mother is neutral,
            // otherwise the one with the same sign as the mother.
            if ( ( ( parentCh3 == 0 && dauCh3 < 0 ) ||
                   ( parentCh3 * dauCh3 > 0 ) ) &&
                 daugE > max_E ) {
                max_E = daugE;
                max_index = iDaug;
            }
        }
        return max_index;
    }

    bool inFiducialFSRregion( const EvtParticle* parent,
                              const double energyCutOff,
                              const double deltaRCutOff )
    {
        // If no cuts are defined, everything is by definition "in"
        if ( energyCutOff <= 0.0 && deltaRCutOff <= 0.0 ) {
            return true;
        }

        // We need the axis for the deltaR check
        EvtVector4R decayAxis;
        const int leading = findChargedChildWithMaxE( parent );
        if ( leading != -1 ) {
            decayAxis = parent->getDaug( leading )->getP4LabBeforeFSR();
        }

        bool allInFiducial = true;

        // Iterate over ALL FSR photons (no filters in the Master Loop)
        forEachFSR( parent, 0.0, 0.0,
                    [&]( const EvtParticle* photon )
                    {
                        // Check our local criteria
                        if ( photon->getP4().get( 0 ) <= energyCutOff ||
                             photonDeltaREtaPhi( photon->getP4Lab(),
                                                 decayAxis ) <= deltaRCutOff ) {
                            allInFiducial = false;
                            return false;    // Found a failure: BREAK early!
                        }
                        return true;    // Photon is fine: CONTINUE
                    } );

        return allInFiducial;
    }

    template <typename F>
    void forEachFSR( const EvtParticle* parent, const double energyCutOff,
                     const double deltaRCutOff, F action )
    {
        const bool applyFilters = ( energyCutOff > 0 || deltaRCutOff > 0 );
        EvtVector4R axis;
        if ( applyFilters ) {
            const int leading = findChargedChildWithMaxE( parent );
            if ( leading != -1 ) {
                axis = parent->getDaug( leading )->getP4LabBeforeFSR();
            }
        }

        for ( std::size_t i{ 0 }; i < parent->getNDaug(); ++i ) {
            const EvtParticle* child = parent->getDaug( i );
            if ( child->getAttribute( "FSR" ) == 1 ) {
                if ( applyFilters ) {
                    if ( child->getP4().get( 0 ) <= energyCutOff ) {
                        continue;
                    }
                    if ( photonDeltaREtaPhi( child->getP4Lab(), axis ) <=
                         deltaRCutOff ) {
                        continue;
                    }
                }
                // Execute the specific logic (inline)
                if ( !action( child ) ) {
                    break;
                }
            }
        }
    }

    std::size_t countFSRphotons( const EvtParticle* parent,
                                 const double energyCutOff,
                                 const double deltaRCutOff )
    {
        std::size_t nFSRphotons{ 0 };
        forEachFSR( parent, energyCutOff, deltaRCutOff,
                    [&]( const EvtParticle* )
                    {
                        nFSRphotons++;
                        return true;
                    } );
        return nFSRphotons;
    }

    double sumFSRenergy( const EvtParticle* parent, const double energyCutOff,
                         const double deltaRCutOff )
    {
        double sum{ 0.0 };
        forEachFSR( parent, energyCutOff, deltaRCutOff,
                    [&]( const EvtParticle* photon )
                    {
                        sum += photon->getP4Lab().get( 0 );
                        return true;
                    } );
        return sum;
    }

    double minFSRenergy( const EvtParticle* parent, const double energyCutOff,
                         const double deltaRCutOff )
    {
        double minE{ 0.0 };
        forEachFSR( parent, energyCutOff, deltaRCutOff,
                    [&]( const EvtParticle* photon )
                    {
                        const double energy = photon->getP4Lab().get( 0 );
                        minE = ( minE == 0 ) ? energy : std::min( minE, energy );
                        return true;    // Keep iterating
                    } );
        return minE;
    }

    double maxFSRenergy( const EvtParticle* parent, const double energyCutOff,
                         const double deltaRCutOff )
    {
        double maxE{ 0.0 };
        forEachFSR( parent, energyCutOff, deltaRCutOff,
                    [&]( const EvtParticle* photon )
                    {
                        maxE = std::max( maxE, photon->getP4Lab().get( 0 ) );
                        return true;
                    } );
        return maxE;
    }

    double pseudoRapidity( const EvtVector4R& p4 )
    {
        const double p = p4.d3mag();
        if ( p == 0.0 ) {
            return 0.0;
        }

        const double pz = p4.get( 3 );

        // Handle the beamline divergence (theta = 0 or theta = pi)
        if ( p == pz ) {
            return std::numeric_limits<double>::infinity();
        }
        if ( p == -pz ) {
            return -std::numeric_limits<double>::infinity();
        }

        // Standard eta calculation using the momentum components
        return 0.5 * std::log( ( p + pz ) / ( p - pz ) );
    }

    double phi( const EvtVector4R& p4mom )
    {
        return p4mom.get( 1 ) == 0.0 && p4mom.get( 2 ) == 0.0
                 ? 0.0
                 : atan2( p4mom.get( 2 ), p4mom.get( 1 ) );
    }

    double phi_mpi_pi( const double x )
    {
        if ( std::isnan( x ) ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        // std::remainder calculates x - n*y, where n is the nearest integer to x/y.
        // This wraps any value into [-pi, pi].
        return std::remainder( x, 2.0 * EvtConst::pi );
    }

    double deltaREtaPhi( const EvtVector4R& p1, const EvtVector4R& p2 )
    {
        const double deta = pseudoRapidity( p2 ) - pseudoRapidity( p1 );
        const double dphi = phi_mpi_pi( phi( p2 ) - phi( p1 ) );

        return std::sqrt( deta * deta + dphi * dphi );
    }

    double photonDeltaREtaPhi( const EvtVector4R& p1, const EvtVector4R& p2 )
    {
        const double relDirection =
            std::abs( phi_mpi_pi( phi( p2 ) - phi( p1 ) ) ) > EvtConst::pi / 2
                ? -1.0
                : 1.0;

        return deltaREtaPhi( p1, relDirection * p2 );
    }

    double getCosTheta( const EvtVector4R& p1, const EvtVector4R& p2 )
    {
        const double mag1 = p1.d3mag();
        const double mag2 = p2.d3mag();
        if ( mag1 > 1e-10 && mag2 > 1e-10 ) {
            const double cosTheta = p1.dot( p2 ) / ( mag1 * mag2 );
            return std::max( -1.0, std::min( cosTheta, 1.0 ) );
        }
        return std::numeric_limits<double>::quiet_NaN();
    }

    double safeACosInDegrees( const double cosValue )
    {
        if ( std::isnan( cosValue ) ) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        return std::acos( std::max( -1.0, std::min( cosValue, 1.0 ) ) ) *
               EvtConst::radToDegrees;
    }

    double getOpeningAngle( const EvtVector4R& p1, const EvtVector4R& p2,
                            const EvtVector4R& pParent, const bool deadCone )
    {
        const double cosTheta = getCosTheta( p1, p2 );

        if ( !deadCone ) {
            return Utils::safeACosInDegrees( cosTheta );
        } else {
            // Dead Cone logic: Angle (radians) / (2 * m_child / M_parent)
            const double angle = std::acos(
                std::max( -1.0, std::min( cosTheta, 1.0 ) ) );
            const double denom = 2.0 * p2.mass() / pParent.mass();
            return ( denom > 1e-10 ) ? ( angle / denom )
                                     : std::numeric_limits<double>::quiet_NaN();
        }
    };

    double mPrimeDalitz( const EvtVector4R& p1, const EvtVector4R& p2,
                         const EvtVector4R& p3, const EvtVector4R& pParent )
    {
        const double m12 = ( p1 + p2 ).mass();
        const double M = pParent.mass();
        const double m1 = p1.mass();
        const double m2 = p2.mass();
        const double m3 = p3.mass();

        // Limits of the invariant mass m12
        const double m12_min = m1 + m2;
        const double m12_max = M - m3;

        return ( 1.0 / EvtConst::pi ) *
               std::acos( 2.0 * ( m12 - m12_min ) / ( m12_max - m12_min ) - 1.0 );
    }

    double thetaPrimeDalitz( const EvtVector4R& p1, const EvtVector4R& p2,
                             const EvtVector4R& p3, const EvtVector4R& pParent )
    {
        const double MSq = pParent.mass2();
        const double m1Sq = p1.mass2();
        const double m2Sq = p2.mass2();
        const double m3Sq = p3.mass2();

        const double m12Sq = ( p1 + p2 ).mass2();
        const double m13Sq = ( p1 + p3 ).mass2();
        const double m12 = std::sqrt( m12Sq );

        const double en1 = ( m12Sq - m2Sq + m1Sq ) / ( 2.0 * m12 );
        const double en3 = ( MSq - m12Sq - m3Sq ) / ( 2.0 * m12 );

        const double p1_12 = std::sqrt( en1 * en1 - m1Sq );
        const double p3_12 = std::sqrt( en3 * en3 - m3Sq );

        const double cosTheta = ( -m13Sq + m1Sq + m3Sq + 2.0 * en1 * en3 ) /
                                ( 2.0 * p1_12 * p3_12 );

        return std::acos( cosTheta ) / EvtConst::pi;
    }

    bool hasQuark( const EvtParticle* particle, const int flavor )
    {
        if ( !particle )
            return false;

        int apdg = std::abs( particle->getPDGId() );

        // Particles with |PDG| < 100 are leptons, bosons, or quarks themselves.
        // Standard hadrons are 3 or 4 digits (or 5+ for excited/exotic states).
        if ( apdg < 100 )
            return false;

        // Normalize to the standard 4-digit constituent block for hadrons
        // (e.g., 521 for B+, 10521 for B*+, etc.)
        if ( apdg > 9999 ) {
            apdg %= 10000;
        }

        // Extract the quark digits: n q1 q2 q3 (n is the multiplier for higher states)
        int q1 = ( apdg / 1000 ) % 10;
        int q2 = ( apdg / 100 ) % 10;
        int q3 = ( apdg / 10 ) % 10;

        return ( q1 == flavor || q2 == flavor || q3 == flavor );
    }

}    // namespace EvtGenTest::Utils
