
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

#include "EvtGenModels/EvtSll.hh"

#include "EvtGenBase/EvtDiracSpinor.hh"
#include "EvtGenBase/EvtGenKine.hh"
#include "EvtGenBase/EvtPDL.hh"
#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtReport.hh"
#include "EvtGenBase/EvtVector4C.hh"

#include <cassert>
#include <iostream>
#include <string>

std::string EvtSll::getName() const
{
    return "SLL";
}

EvtDecayBase* EvtSll::clone() const
{
    return new EvtSll;
}

void EvtSll::init()
{
    // perform checks
    checkNArg( 0 );
    checkNDaug( 2 );

    checkSpinParent( EvtSpinType::SCALAR );

    checkSpinDaughter( 0, EvtSpinType::DIRAC );
    checkSpinDaughter( 1, EvtSpinType::DIRAC );

    // enforce consistent order of the decay products

    const int parId = EvtPDL::getStdHep( getParentId() );
    const int lep1ID = EvtPDL::getStdHep( getDaug( 0 ) );
    const int lep2ID = EvtPDL::getStdHep( getDaug( 1 ) );

    bool swap{ false };
    if ( abs( lep1ID ) == abs( lep2ID ) ) {
        // in case of same-flavour leptons, use sign of PDG codes of parent and daughters:
        // +ve -> +ve -ve
        // or
        // -ve -> -ve +ve
        swap = ( parId > 0 ) ? ( lep1ID < 0 ) : ( lep1ID > 0 );
    } else {
        // in case of different-flavour leptons, use decending order of abs(PDG code)
        // X -> heavier lighter
        swap = abs( lep1ID ) < abs( lep2ID );
    }

    if ( swap ) {
        EvtGenReport( EVTGEN_WARNING, "EvtGen" )
            << "SLL model reordering daughters" << std::endl;
        this->reorderDaugs( { 1, 0 } );
    }
}

void EvtSll::initProbMax()
{
    const int eID = abs( EvtPDL::getStdHep( EvtPDL::getId( "e-" ) ) );
    const int muID = abs( EvtPDL::getStdHep( EvtPDL::getId( "mu-" ) ) );
    const int tauID = abs( EvtPDL::getStdHep( EvtPDL::getId( "tau-" ) ) );

    const int lep1ID = abs( EvtPDL::getStdHep( getDaug( 0 ) ) );
    const int lep2ID = abs( EvtPDL::getStdHep( getDaug( 1 ) ) );

    // Modify probability based on lepton pair (including lepton violation modes)
    if ( lep1ID == tauID && lep2ID == tauID ) {
        // tau tau
        setProbMax( 1000.0 );
    } else if ( lep1ID == tauID && lep2ID == muID ) {
        // tau mu
        setProbMax( 400.0 );
    } else if ( lep1ID == tauID && lep2ID == eID ) {
        // tau e
        setProbMax( 400.0 );
    } else if ( lep1ID == muID && lep2ID == muID ) {
        // mu mu
        setProbMax( 4.0 );
    } else if ( lep1ID == muID && lep2ID == eID ) {
        // mu e
        setProbMax( 2.0 );
    } else if ( lep1ID == eID && lep2ID == eID ) {
        // e e
        setProbMax( 1e-4 );
    } else {
        // Should never reach here!
        assert( false );
    }
}

void EvtSll::decay( EvtParticle* p )
{
    p->initializePhaseSpace( getNDaug(), getDaugs() );

    const EvtParticle* l1 = p->getDaug( 0 );
    const EvtParticle* l2 = p->getDaug( 1 );

    const EvtVector4R p4_p{ p->mass(), 0.0, 0.0, 0.0 };

    const int parId{ p->getPDGId() };

    for ( int i{ 0 }; i < 2; ++i ) {
        for ( int j{ 0 }; j < 2; ++j ) {
            const EvtVector4C current{
                EvtLeptonVACurrent( l1->spParent( i ), l2->spParent( j ) ) };

            // Apply CP conjugation for anti-particles
            if ( parId < 0 ) {
                vertex( i, j, ::conj( p4_p * current ) );
            } else {
                vertex( i, j, p4_p * current );
            }
        }
    }
}
