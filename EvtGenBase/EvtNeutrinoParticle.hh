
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

#ifndef EVTNEUTRINOPARTICLE_HH
#define EVTNEUTRINOPARTICLE_HH

/// @addtogroup EvtGenBase
/// @{

#include "EvtGenBase/EvtDiracSpinor.hh"
#include "EvtGenBase/EvtParticle.hh"
class EvtId;
class EvtVector4R;

/**
 * @class EvtNeutrinoParticle
 * @brief Concrete EvtParticle for massless spin-1/2 neutrinos (EvtSpinType::NEUTRINO).
 *
 * @details Neutrinos have a single helicity state (purely left-handed / negative
 * helicity). The wave-function is accessed via the dedicated
 * spNeutrino() / spParentNeutrino() accessors rather than the generic sp(int).
 * The spinors follow Sakurai p. 167-169 and Renton p. 126.
 *
 * @note Copy construction and assignment are private and unimplemented.
 */
class EvtNeutrinoParticle : public EvtParticle {
  public:
    /**
     * Default constructor.
     */
    EvtNeutrinoParticle() = default;
    /**
     * Initialise from an EvtVector4R 4-momentum.
     *
     * @param part_n  EvtGen particle identity.
     * @param p4      4-momentum in the parent rest frame.
     */
    void init( EvtId part_n, const EvtVector4R& p4 ) override;
    /**
     * Return the neutrino spinor in the parent rest frame.
     */
    EvtDiracSpinor spParentNeutrino() const override;
    /**
     * Return the neutrino spinor in the particle's own rest frame.
     */
    EvtDiracSpinor spNeutrino() const override;
    /**
     * Return the 1×1 identity matrix (neutrino has a single helicity state).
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

  private:
    EvtDiracSpinor m_spinor_rest;    ///< Neutrino spinor in the particle's own rest frame.
    EvtDiracSpinor m_spinor_parent;    ///< Neutrino spinor in the parent rest frame.

    EvtNeutrinoParticle( const EvtNeutrinoParticle& n );    ///< Not implemented.
    EvtNeutrinoParticle& operator=( const EvtNeutrinoParticle& n );    ///< Not implemented.
};

/// @}
#endif
