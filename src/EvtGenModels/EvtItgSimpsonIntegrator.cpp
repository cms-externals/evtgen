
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

#include "EvtGenModels/EvtItgSimpsonIntegrator.hh"

#include "EvtGenBase/EvtReport.hh"

#include "EvtGenModels/EvtItgAbsFunction.hh"

#include <cmath>
#include <iostream>

using std::endl;

EvtItgSimpsonIntegrator::EvtItgSimpsonIntegrator(
    const EvtItgAbsFunction& theFunction, double precision, int maxLoop ) :
    EvtItgAbsIntegrator( theFunction ),
    m_precision( precision ),
    m_maxLoop( maxLoop )
{
}

double EvtItgSimpsonIntegrator::evaluateIt( double lower, double higher ) const
{
    double result( 0.0 );
    double st( 0.0 ), ost( 0.0 );
    double s( 0.0 ), olds( 0.0 );

    for ( int j = 1; j < m_maxLoop; ++j ) {
        // Calculate the trapezoidal approximation for 2^(j-1) intervals
        st = trapezoid( lower, higher, j, result );

        // Apply Simpson's refinement (Richardson extrapolation)
        // Note: s cannot be calculated for the very first iteration (j=1)
        if ( j > 1 ) {
            s = ( 4.0 * st - ost ) / 3.0;
        }

        // Convergence check: Start comparing after we have at least two Simpson estimates
        if ( j > 2 ) {
            const double absDiff = std::fabs( s - olds );

            // Check both relative tolerance (m_precision) AND absolute floor (1.0e-20)
            if ( absDiff < m_precision * std::fabs( olds ) || absDiff < 1.0e-20 ) {
                return s;
            }
        }

        // Update state for the next iteration
        olds = s;
        ost = st;
    }

    EvtGenReport( EVTGEN_ERROR, "EvtGen" )
        << "Severe error in EvtItgSimpsonIntegrator.  Failed to converge after loop with 2**"
        << m_maxLoop << " calls to the integrand in." << endl;

    return 0.0;
}
