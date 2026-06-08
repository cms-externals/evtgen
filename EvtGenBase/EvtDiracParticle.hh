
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

#ifndef EVTDIRACPARTICLE_HH
#define EVTDIRACPARTICLE_HH

/// @addtogroup EvtGenBase
/// @{

#include "EvtGenBase/EvtDiracSpinor.hh"
#include "EvtGenBase/EvtParticle.hh"

class EvtId;
class EvtVector4R;

/**
 * @class EvtDiracParticle
 * @brief Concrete EvtParticle for spin-1/2 Dirac fermions (EvtSpinType::DIRAC).
 *
 * @details Internally spin states are described by 2 Dirac spinors in the particle's own rest frame (@c m_spinorRest)
 * and 2 spinors in the parent rest frame (@c m_spinorParent).
 *
 * @note Copy construction and assignment are private and unimplemented.
 */
class EvtDiracParticle : public EvtParticle {
  public:
    /**
     * Default constructor.
     */
    EvtDiracParticle() = default;
    /**
     * Initialise from an EvtVector4R 4-momentum; spinors are computed automatically.
     *
     * @param part_n  EvtGen particle ID.
     * @param p4      4-momentum in the parent rest frame.
     */
    void init( EvtId part_n, const EvtVector4R& p4 ) override;
    /**
     * Initialise with explicit spinors (2 rest-frame + 2 parent-frame).
     *
     * @param part_n  EvtGen particle ID.
     * @param p4      4-momentum in the parent rest frame.
     * @param prod1   First spinor in the parent rest frame.
     * @param prod2   Second spinor in the parent rest frame.
     * @param rest1   First spinor in the particle's own rest frame.
     * @param rest2   Second spinor in the particle's own rest frame.
     */
    void init( EvtId part_n, const EvtVector4R& p4, const EvtDiracSpinor& prod1,
               const EvtDiracSpinor& prod2, const EvtDiracSpinor& rest1,
               const EvtDiracSpinor& rest2 );
    /**
     * Return the i-th Dirac spinor in the parent rest frame.
     *
     * @param i  Spin state index (0 or 1).
     */
    EvtDiracSpinor spParent( int i ) const override
    {
        return m_spinorParent[i];
    }
    /**
     * Return the i-th Dirac spinor in the particle's own rest frame.
     *
     * @param i  Spin state index (0 or 1).
     */
    EvtDiracSpinor sp( int i ) const override { return m_spinorRest[i]; }
    /**
     * Return the 2×2 rotation matrix to the helicity basis.
     */
    EvtSpinDensity rotateToHelicityBasis() const override;
    /**
     * Return the 2×2 rotation matrix to the helicity basis with Euler rotation.
     *
     * @param alpha  First Euler angle (radians).
     * @param beta   Second Euler angle (radians).
     * @param gamma  Third Euler angle (radians).
     */
    EvtSpinDensity rotateToHelicityBasis( double alpha, double beta,
                                          double gamma ) const override;

    /**
     * Copy constructor — deleted; EvtDiracParticle is non-copyable.
     */
    EvtDiracParticle( const EvtDiracParticle& ) = delete;
    /**
     * Copy-assignment operator — deleted; EvtDiracParticle is non-copyable.
     */
    EvtDiracParticle& operator=( const EvtDiracParticle& ) = delete;

  private:
    EvtDiracSpinor m_spinorRest[2];    ///< Two Dirac spinors in the particle's own rest frame.
    EvtDiracSpinor m_spinorParent[2];    ///< Two Dirac spinors in the parent rest frame.
};

/// @}
#endif
