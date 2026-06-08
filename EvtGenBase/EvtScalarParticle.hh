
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

#ifndef EVTSCALARPARTICLE_HH
#define EVTSCALARPARTICLE_HH

/// @addtogroup EvtGenBase
/// @{

#include "EvtGenBase/EvtParticle.hh"
class EvtId;

/**
 * @class EvtScalarParticle
 * @brief Concrete EvtParticle implementation for spin-0 (scalar) particles (EvtSpinType::SCALAR).
 *
 * @details Scalar particles have single spin state and no polarisation vectors.
 * The rotateToHelicityBasis() method returns a 1×1 identity matrix.
 *
 * @note Copy construction and assignment are private and unimplemented.
 */
class EvtScalarParticle : public EvtParticle {
  public:
    /**
     * Default constructor.
     */
    EvtScalarParticle() {}

    /**
     * Initialise from explicit 4-momentum components.
     *
     * @param part_n  EvtGen particle identity.
     * @param e       Energy component.
     * @param px      x-momentum component.
     * @param py      y-momentum component.
     * @param pz      z-momentum component.
     */
    void init( EvtId part_n, double e, double px, double py, double pz );
    /**
     * Initialise from an EvtVector4R 4-momentum.
     *
     * @param part_n  EvtGen particle identity.
     * @param p       4-momentum in the parent rest frame.
     */
    void init( EvtId part_n, const EvtVector4R& p ) override;

    /**
     * Return the 1×1 identity matrix (scalar has a single spin state).
     */
    EvtSpinDensity rotateToHelicityBasis() const override;
    /**
     * Return the 1×1 identity matrix regardless of Euler angles.
     *
     * @param alpha  First Euler angle (unused).
     * @param beta   Second Euler angle (unused).
     * @param gamma  Third Euler angle (unused).
     */
    EvtSpinDensity rotateToHelicityBasis( double alpha, double beta,
                                          double gamma ) const override;

    /**
     * Copy constructor — deleted; EvtScalarParticle is non-copyable.
     */
    EvtScalarParticle( const EvtScalarParticle& ) = delete;
    /**
     * Copy-assignment operator — deleted; EvtScalarParticle is non-copyable.
     */
    EvtScalarParticle& operator=( const EvtScalarParticle& ) = delete;
};

/// @}
#endif
