
/***********************************************************************
* Copyright 1998-2021 CERN for the benefit of the EvtGen authors       *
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

#include "EvtGenModels/EvtHQET3FF.hh"

#include "EvtGenBase/EvtId.hh"
#include "EvtGenBase/EvtPDL.hh"
#include "EvtGenBase/EvtReport.hh"

#include <cmath>
#include <cstdlib>
#include <iostream>

EvtHQET3FF::EvtHQET3FF( double hqetha1_1, double hqetrho2, double hqetr0_1,
                        double hqetr1_1, double hqetr2_1 ) :
    m_ha1_1( hqetha1_1 ),
    m_rho2( hqetrho2 ),
    m_r0_1( hqetr0_1 ),
    m_r1_1( hqetr1_1 ),
    m_r2_1( hqetr2_1 )
{
}

EvtHQET3FF::EvtHQET3FF( double hqetv1_1, double hqetrho2, double hqetdelta ) :
    m_v1_1( hqetv1_1 ), m_rho2( hqetrho2 ), m_d1_1( hqetdelta )

{
}

void EvtHQET3FF::getscalarff( EvtId parent, EvtId, double t, double mass,
                              double* fp, double* f0 )
{
    const double mb = EvtPDL::getMeanMass( parent );
    const double w = ( ( mb * mb ) + ( mass * mass ) - t ) / ( 2.0 * mb * mass );

    // Form factors have a general form, with parameters passed in
    // from the arguments.

    // Use dispersion relation parametrization from
    // I.Caprini, L.Lelluch, M.Neubert, Nucl. Phys. B 530,153(1998)
    const double z = ( sqrt( w + 1 ) - sqrt( 2. ) ) /
                     ( sqrt( w + 1 ) + sqrt( 2. ) );
    const double v1 = m_v1_1 *
                      ( 1. - 8. * m_rho2 * z + ( 51. * m_rho2 - 10. ) * z * z -
                        ( 252. * m_rho2 - 84. ) * z * z * z );

    *fp = 0.5 * ( mass + mb ) / sqrt( mass * mb ) * v1;

    const double s1 = ( 1 + m_d1_1 * ( -0.019 + 0.041 * ( w - 1 ) -
                                       0.015 * pow( w - 1, 2. ) ) ) *
                      v1;

    *f0 = sqrt( mass * mb ) / ( mass + mb ) * ( w + 1 ) * s1;

    return;
}

void EvtHQET3FF::getvectorff( EvtId parent, EvtId, double t, double mass,
                              double* a1f, double* a2f, double* vf, double* a0f )
{
    const double mb = EvtPDL::getMeanMass( parent );
    const double w = ( ( mb * mb ) + ( mass * mass ) - t ) / ( 2.0 * mb * mass );

    // Form factors have a general form, with parameters passed in
    // from the arguments.

    const double rstar = ( 2.0 * sqrt( mb * mass ) ) / ( mb + mass );

    // Use disparsion relation parametrization from
    // I.Caprini, L.Lelluch, M.Neubert, Nucl. Phys. B 530,153(1998)
    const double z = ( sqrt( w + 1 ) - sqrt( 2. ) ) /
                     ( sqrt( w + 1 ) + sqrt( 2. ) );
    const double ha1 = m_ha1_1 *
                       ( 1. - 8. * m_rho2 * z + ( 53. * m_rho2 - 15. ) * z * z -
                         ( 231. * m_rho2 - 91. ) * z * z * z );
    const double r0 = m_r0_1 - 0.11 * ( w - 1 ) + 0.01 * ( w - 1 ) * ( w - 1 );
    const double r1 = m_r1_1 - 0.12 * ( w - 1 ) + 0.05 * ( w - 1 ) * ( w - 1 );
    const double r2 = m_r2_1 + 0.11 * ( w - 1 ) - 0.06 * ( w - 1 ) * ( w - 1 );

    *a1f = ( 1.0 - ( t / ( ( mb + mass ) * ( mb + mass ) ) ) ) * ha1;
    *a1f = ( *a1f ) / rstar;
    *a2f = ( r2 / rstar ) * ha1;
    *vf = ( r1 / rstar ) * ha1;
    *a0f = ( r0 / rstar ) * ha1;

    return;
}

void EvtHQET3FF::gettensorff( EvtId, EvtId, double, double, double*, double*,
                              double*, double* )
{
    EvtGenReport( EVTGEN_ERROR, "EvtGen" )
        << "Not implemented :gettensorff in EvtHQET3FF.\n";
    ::abort();
}

void EvtHQET3FF::getbaryonff( EvtId, EvtId, double, double, double*, double*,
                              double*, double* )
{
    EvtGenReport( EVTGEN_ERROR, "EvtGen" )
        << "Not implemented :getbaryonff in EvtHQET3FF.\n";
    ::abort();
}

void EvtHQET3FF::getdiracff( EvtId, EvtId, double, double, double*, double*,
                             double*, double*, double*, double* )
{
    EvtGenReport( EVTGEN_ERROR, "EvtGen" )
        << "Not implemented :getdiracff in EvtHQET3FF.\n";
    ::abort();
}

void EvtHQET3FF::getraritaff( EvtId, EvtId, double, double, double*, double*,
                              double*, double*, double*, double*, double*,
                              double* )
{
    EvtGenReport( EVTGEN_ERROR, "EvtGen" )
        << "Not implemented :getraritaff in EvtHQET3FF.\n";
    ::abort();
}
