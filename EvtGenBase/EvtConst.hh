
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

#ifndef EVTCONST_HH
#define EVTCONST_HH

/**
 * @namespace EvtConst
 * @brief Collection of physical and mathematical constants used throughout the project
 */

namespace EvtConst {
    /// @name Mathematical constants
    ///@{
    /**
     * \f$\pi\f$
     */
    inline constexpr double pi = 3.14159265358979323846;

    /**
     * \f$2\pi\f$
     */
    inline constexpr double twoPi = 2.0 * pi;

    /**
     * Conversion factor from radians to degrees
     */
    inline constexpr double radToDegrees = 180.0 / pi;

    /**
     * Conversion factor from degrees to radians
     */
    inline constexpr double degToRadians = pi / 180.0;
    ///@}

    /// @name Physical constants
    ///@{
    /**
     * Speed of light in units of mm/sec
     */
    inline constexpr double c = 2.99792458e11;

    /**
     * Conversion factor \f$10^{12}/c\f$ to obtain lifetime in ps from \f$c\tau\f$ in mm
     */
    inline constexpr double mmToPicoSeconds = 1e12 / c;

    /**
     * Conversion factor \f$c/10^{12}\f$ to obtain \f$c\tau\f$ in mm from lifetime in ps
     */
    inline constexpr double psToMilliMetres = c / 1e12;

    /**
     * Fermi coupling constant, \f$G_F\f$, in units of \f$\mathrm{GeV}^{-2}\f$
     */
    inline constexpr double Fermi = 1.1663787e-5;
    ///@}
}    // namespace EvtConst

#endif
