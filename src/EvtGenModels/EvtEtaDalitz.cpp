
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

#include "EvtGenModels/EvtEtaDalitz.hh"

#include "EvtGenBase/EvtGenKine.hh"
#include "EvtGenBase/EvtPDL.hh"
#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtReport.hh"

#include <string>

void EvtEtaDalitzAbs::init()
{
    // Check Daughters
    checkNDaug( 3 );
    if ( EvtPDL::chg3( getDaug( 2 ) ) != 0 ) {
        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
            << " ETA_DALITZ: third child must be electrically neutral. "
            << std::endl;
        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
            << "Will terminate execution!" << std::endl;
        ::abort();
    }

    checkSpinParent( EvtSpinType::SCALAR );

    checkSpinDaughter( 0, EvtSpinType::SCALAR );
    checkSpinDaughter( 1, EvtSpinType::SCALAR );
    checkSpinDaughter( 2, EvtSpinType::SCALAR );

    std::string name = getName();
    int expectedArgs = 0;

    if ( name == "ETA_DALITZ" ) {
        m_mode = Mode::STANDARD;
        expectedArgs = 0;    // No arguments
    } else if ( name == "ETA_PI0DALITZ" ) {
        m_mode = Mode::PI0;
        expectedArgs = 1;    // Needs alpha
    } else if ( name == "ETAPRIME_DALITZ" ) {
        m_mode = Mode::ETAPRIME;
        expectedArgs = 4;    // Needs a, b, c, d
    } else if ( name == "ETA_FULLDALITZ" ) {
        m_mode = Mode::FULL;
        expectedArgs = 6;    // Needs a, b, c, d, e, f
    }

    // Validate and Load Parameters
    checkNArg( 0, expectedArgs );

    // Pre-load parameters from the decay card
    // Clear and fill the vector
    m_params.resize( expectedArgs );

    if ( m_mode == Mode::PI0 ) {
        m_params = { -0.0135 };    // Default alpha
    } else if ( m_mode == Mode::ETAPRIME ) {
        m_params = { -0.047, -0.069, 0.0, 0.073 };    // Default a, b, c, d
    } else if ( m_mode == Mode::FULL ) {
        m_params = { -1.128, 0.153, 0.0,
                     0.085,  0.0,   0.173 };    // Default a, b, c, d, e, f
    }

    // Overwrite default values if user provides arguments
    for ( int i = 0; i < getNArg(); ++i ) {
        m_params[i] = getArg( i );
    }
}

void EvtEtaDalitzAbs::initProbMax()
{
    switch ( m_mode ) {
        case Mode::STANDARD:
            setProbMax( 2.1 );
            break;
        case Mode::PI0:
        case Mode::ETAPRIME:
        case Mode::FULL:
            setProbMax( 2.5 );
            break;
    }
}

void EvtEtaDalitzAbs::decay( EvtParticle* p )
{
    // Initialise the decay (phase space generation)
    p->initializePhaseSpace( getNDaug(), getDaugs() );

    // Fetch daughter 4-momenta and masses once
    const EvtVector4R p0 = p->getDaug( 0 )->getP4();    // pi+ or pi0
    const EvtVector4R p1 = p->getDaug( 1 )->getP4();    // pi- or pi0
    const EvtVector4R p2 = p->getDaug( 2 )->getP4();    // pi0 or eta

    const double M = p->mass();
    const double m0 = p->getDaug( 0 )->mass();
    const double m1 = p->getDaug( 1 )->mass();
    const double m2 = p->getDaug( 2 )->mass();

    // Q = M_parent - sum(m_daughters)
    const double Q = M - ( m0 + m1 + m2 );

    double amp2 = 0.0;

    // Calculate Amplitude (Matrix Element)

    if ( m_mode == Mode::PI0 ) {
        //The decay amplitude comes from KLOE collab., Phys.Lett. B694 (2011) 16-21.
        const double z0 = ( 3.0 * p0.get( 0 ) - M ) / Q;
        const double z1 = ( 3.0 * p1.get( 0 ) - M ) / Q;
        const double z2 = ( 3.0 * p2.get( 0 ) - M ) / Q;

        const double z = ( 2. / 3. ) * ( z0 * z0 + z1 * z1 + z2 * z2 );

        amp2 = 1.0 + m_params[0] * 2.0 * z;
        if ( amp2 < 0.0 ) {
            amp2 = 0.0;
        }
    } else {
        const double Yfactor = m_mode == Mode::ETAPRIME ? ( m0 + m1 + m2 ) / m0
                                                        : 3.0;

        // Calculate Kinetic Energies in the Parent Rest Frame
        // T = E - m (Masses cached in init())
        const double t0 = p0.get( 0 ) - m0;
        const double t1 = p1.get( 0 ) - m1;
        const double t2 = p2.get( 0 ) - m2;

        // Calculate Dalitz variable Y
        const double Y = ( Yfactor * t2 / Q ) - 1.0;

        if ( m_mode == Mode::STANDARD ) {
            //The decay amplitude comes from Layter et al PRD 7 2565 (1973).
            amp2 = 1.0 - 1.07 * Y;

        } else {
            // Calculate Dalitz variable X
            const double X = sqrt( 3 ) * ( t0 - t1 ) / Q;

            if ( m_mode == Mode::ETAPRIME ) {
                //The decay amplitude comes from BESIII collab, Phys.Rev. D92 (2015) 012014.
                amp2 = 1. + m_params[0] * Y + m_params[1] * Y * Y +
                       m_params[2] * X + m_params[3] * X * X;

            } else if ( m_mode == Mode::FULL ) {
                //The decay amplitude comes from BESIII collab, Phys.Rev. D92 (2015) 012014.
                amp2 = 1. + m_params[0] * Y + m_params[1] * Y * Y +
                       m_params[2] * X + m_params[3] * X * X +
                       m_params[4] * X * Y + m_params[5] * Y * Y * Y;
            }
        }
    }

    const EvtComplex amp( sqrt( amp2 ), 0.0 );

    vertex( amp );

    return;
}
