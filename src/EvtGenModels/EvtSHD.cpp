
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

/***********************************************************************
 * EvtSHD.cpp                                                          *
 *                                                                     *
 * Amplitude-based semileptonic hyperon decay model.                   *
 * Lambda0 -> p+ uses six LQCD form factors by default; the other      *
 * built-in SHD modes use the legacy constant g1/f1 and f2/f1 inputs.  *
 ***********************************************************************/

#include "EvtGenModels/EvtSHD.hh"

#include "EvtGenBase/EvtComplex.hh"
#include "EvtGenBase/EvtConst.hh"
#include "EvtGenBase/EvtDiracParticle.hh"
#include "EvtGenBase/EvtDiracSpinor.hh"
#include "EvtGenBase/EvtGammaMatrix.hh"
#include "EvtGenBase/EvtId.hh"
#include "EvtGenBase/EvtKine.hh"
#include "EvtGenBase/EvtPDL.hh"
#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtReport.hh"
#include "EvtGenBase/EvtSpinDensity.hh"
#include "EvtGenBase/EvtVector4C.hh"
#include "EvtGenBase/EvtVector4R.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>

namespace {

    // Central values of the Lambda -> p Weinberg-basis LQCD form-factor
    // z-expansion coefficients from Bacchio and Konstantinou,
    // Phys. Rev. Lett. 135 (2025) 231901, arXiv:2507.09970v3:
    // F_i/G_i(q2) = a0 + a1*z(q2) + a2*z(q2)^2. The masses entering
    // z(q2), through t_cut = (m_pi + m_K)^2, are read from the PDL table.
    constexpr std::array<double, 3> LQCD_AF1 = { 1.1849, -2.383, -2.47 };
    constexpr std::array<double, 3> LQCD_AF2 = { 0.821, -2.95, 5.0 };
    constexpr std::array<double, 3> LQCD_AF3 = { 0.062, -0.33, 0.68 };
    constexpr std::array<double, 3> LQCD_AG1 = { 0.8178, -1.119, -0.49 };
    constexpr std::array<double, 3> LQCD_AG2 = { -0.082, 0.66, -1.0 };
    constexpr std::array<double, 3> LQCD_AG3 = { -5.14, 26.9, -42.0 };

    double pdlMeanMass( const char* particleName )
    {
        return EvtPDL::getMeanMass( EvtPDL::getId( particleName ) );
    }

    double lqcdTcut()
    {
        const double pionMass = pdlMeanMass( "pi+" );
        const double kaonMass = pdlMeanMass( "K+" );

        return ( pionMass + kaonMass ) * ( pionMass + kaonMass );
    }

    double lqcdZExpansion( const std::array<double, 3>& a, const double q2,
                           const double tcut )
    {
        const double rootTcut = std::sqrt( tcut );
        const double delta = std::max( 0.0, tcut - q2 );
        const double rootTcutMinusQ2 = std::sqrt( delta );
        const double z = ( rootTcutMinusQ2 - rootTcut ) /
                         ( rootTcutMinusQ2 + rootTcut );
        return a[0] + a[1] * z + a[2] * z * z;
    }

    double maxParentSpinProb( const EvtSpinDensity& spinDensity )
    {
        const double rho00 = real( spinDensity.get( 0, 0 ) );
        const double rho11 = real( spinDensity.get( 1, 1 ) );
        const double delta = rho00 - rho11;
        const double discriminant = delta * delta +
                                    4.0 * abs2( spinDensity.get( 0, 1 ) );

        // The discriminant is non-negative analytically; clamp it to guard
        // the square root against small numerical excursions.
        return 0.5 *
               ( rho00 + rho11 + std::sqrt( std::max( 0.0, discriminant ) ) );
    }

    bool isAllowedLeptonPair( const EvtId leptonId, const EvtId nuId )
    {
        return ( leptonId == EvtPDL::getId( "mu-" ) &&
                 nuId == EvtPDL::getId( "anti-nu_mu" ) ) ||
               ( leptonId == EvtPDL::getId( "mu+" ) &&
                 nuId == EvtPDL::getId( "nu_mu" ) ) ||
               ( leptonId == EvtPDL::getId( "e-" ) &&
                 nuId == EvtPDL::getId( "anti-nu_e" ) ) ||
               ( leptonId == EvtPDL::getId( "e+" ) &&
                 nuId == EvtPDL::getId( "nu_e" ) );
    }

    bool isLambdaToProtonMode( const EvtId parentId, const EvtId baryonId )
    {
        return ( parentId == EvtPDL::getId( "Lambda0" ) &&
                 baryonId == EvtPDL::getId( "p+" ) ) ||
               ( parentId == EvtPDL::getId( "anti-Lambda0" ) &&
                 baryonId == EvtPDL::getId( "anti-p-" ) );
    }

    bool setLegacyRatios( const EvtId parentId, const EvtId baryonId,
                          double& g1f1, double& f2f1 )
    {
        // Legacy constant form-factor ratios g1/f1 and f2/f1. These values
        // reproduce the original probability-based EvtSHD implementation and
        // are the SM inputs used in Chang, Gonzalez-Alonso and Martin Camalich,
        // Phys. Rev. Lett. 114 (2015) 161802, arXiv:1412.8484.
        // Lambda0 -> p+ defaults to LQCD when no decay-file arguments are given;
        // the legacy Lambda0 -> p+ values are documented here for continuity.
        if ( isLambdaToProtonMode( parentId, baryonId ) ) {
            // Lambda0 -> p+ and charge conjugate.
            g1f1 = 0.718;
            f2f1 = 1.066;
            return true;
        }

        // Sigma- -> n0 and charge-conjugate/mirrored legacy entries.
        // Keep the additional charge-mirrored entries accepted by legacy EvtSHD.
        if ( ( parentId == EvtPDL::getId( "Sigma-" ) &&
               baryonId == EvtPDL::getId( "n0" ) ) ||
             ( parentId == EvtPDL::getId( "anti-Sigma+" ) &&
               baryonId == EvtPDL::getId( "anti-n0" ) ) ||
             ( parentId == EvtPDL::getId( "anti-Sigma-" ) &&
               baryonId == EvtPDL::getId( "n0" ) ) ||
             ( parentId == EvtPDL::getId( "Sigma+" ) &&
               baryonId == EvtPDL::getId( "anti-n0" ) ) ) {
            g1f1 = -0.34;
            f2f1 = -1.297;
            return true;
        }

        // Xi- -> Sigma0 and charge conjugate.
        if ( ( parentId == EvtPDL::getId( "Xi-" ) &&
               baryonId == EvtPDL::getId( "Sigma0" ) ) ||
             ( parentId == EvtPDL::getId( "anti-Xi+" ) &&
               baryonId == EvtPDL::getId( "anti-Sigma0" ) ) ) {
            g1f1 = 1.21;
            f2f1 = 2.609;
            return true;
        }

        // Xi- -> Lambda0 and charge conjugate.
        if ( ( parentId == EvtPDL::getId( "Xi-" ) &&
               baryonId == EvtPDL::getId( "Lambda0" ) ) ||
             ( parentId == EvtPDL::getId( "anti-Xi+" ) &&
               baryonId == EvtPDL::getId( "anti-Lambda0" ) ) ) {
            g1f1 = 0.25;
            f2f1 = 0.085;
            return true;
        }

        // Xi0 -> Sigma+ and charge-conjugate/mirrored legacy entries.
        // Keep the additional charge-mirrored entries accepted by legacy EvtSHD.
        if ( ( parentId == EvtPDL::getId( "Xi0" ) &&
               baryonId == EvtPDL::getId( "Sigma+" ) ) ||
             ( parentId == EvtPDL::getId( "anti-Xi0" ) &&
               baryonId == EvtPDL::getId( "anti-Sigma-" ) ) ||
             ( parentId == EvtPDL::getId( "Xi0" ) &&
               baryonId == EvtPDL::getId( "anti-Sigma+" ) ) ||
             ( parentId == EvtPDL::getId( "anti-Xi0" ) &&
               baryonId == EvtPDL::getId( "Sigma-" ) ) ) {
            g1f1 = 1.21;
            f2f1 = 2.597;
            return true;
        }

        return false;
    }

}    // namespace

void EvtSHD::init()
{
    checkNDaug( 3 );

    checkSpinParent( EvtSpinType::DIRAC );
    checkSpinDaughter( 0, EvtSpinType::DIRAC );
    checkSpinDaughter( 1, EvtSpinType::DIRAC );
    checkSpinDaughter( 2, EvtSpinType::NEUTRINO );

    if ( !isAllowedLeptonPair( getDaug( 1 ), getDaug( 2 ) ) ) {
        EvtGenReport( EVTGEN_INFO, "EvtSHD" )
            << "Daughters must be: baryon, lepton, (anti)neutrino" << std::endl;
        ::abort();
    }

    const EvtId parentId = getParentId();
    const EvtId baryonId = getDaug( 0 );

    checkNArg( 0, 2 );

    if ( getNArg() == 2 ) {
        m_ffSource = FormFactorSource::Legacy;
        m_g1f1 = getArg( 0 );
        m_f2f1 = getArg( 1 );
        return;
    }

    if ( isLambdaToProtonMode( parentId, baryonId ) ) {
        m_ffSource = FormFactorSource::LQCD;
        return;
    }

    if ( setLegacyRatios( parentId, baryonId, m_g1f1, m_f2f1 ) ) {
        m_ffSource = FormFactorSource::Legacy;
        return;
    }

    EvtGenReport( EVTGEN_INFO, "EvtSHD" )
        << "Unknown SHD mode. Supply 2 decay-file parameters: g1/f1 and f2/f1."
        << std::endl;
    ::abort();
}

void EvtSHD::initProbMax()
{
    const double parentMass = EvtPDL::getMass( getParentId() );
    const double baryonMass = EvtPDL::getMass( getDaug( 0 ) );
    const double leptonMass = EvtPDL::getMass( getDaug( 1 ) );
    const double neutrinoMass = 0.0;

    const double q2min = ( leptonMass + neutrinoMass ) *
                         ( leptonMass + neutrinoMass );
    const double q2max = ( parentMass - baryonMass ) *
                         ( parentMass - baryonMass );

    auto diracParent = std::make_unique<EvtDiracParticle>();
    diracParent->noLifeTime();
    diracParent->init( getParentId(), EvtVector4R( parentMass, 0.0, 0.0, 0.0 ) );

    diracParent->setDiagonalSpinDensity();

    EvtAmp amp;
    EvtId daughters[3] = { getDaug( 0 ), getDaug( 1 ), getDaug( 2 ) };
    amp.init( getParentId(), 3, daughters );
    diracParent->makeDaughters( 3, daughters );

    EvtParticle* baryon = diracParent->getDaug( 0 );
    EvtParticle* lepton = diracParent->getDaug( 1 );
    EvtParticle* neutrino = diracParent->getDaug( 2 );
    baryon->noLifeTime();
    lepton->noLifeTime();
    neutrino->noLifeTime();

    double maxProb = 0.0;
    const int nQ2Steps = 200;

    for ( int i = 0; i <= nQ2Steps; ++i ) {
        const double q2 = q2min + i * ( q2max - q2min ) / nQ2Steps;
        const double baryonEnergy = ( parentMass * parentMass +
                                      baryonMass * baryonMass - q2 ) /
                                    ( 2.0 * parentMass );

        double pstar = 0.0;
        if ( i != 0 ) {
            pstar = std::sqrt( ( q2 - ( leptonMass + neutrinoMass ) *
                                          ( leptonMass + neutrinoMass ) ) *
                               ( q2 - ( leptonMass - neutrinoMass ) *
                                          ( leptonMass - neutrinoMass ) ) ) /
                    ( 2.0 * std::sqrt( q2 ) );
        }

        const double baryonP = std::sqrt( std::max(
            0.0, baryonEnergy * baryonEnergy - baryonMass * baryonMass ) );

        EvtVector4R p4Baryon;
        if ( i != nQ2Steps ) {
            p4Baryon.set( baryonEnergy, 0.0, 0.0, -baryonP );
        } else {
            p4Baryon.set( baryonMass, 0.0, 0.0, 0.0 );
        }

        const EvtVector4R wBoost( parentMass - baryonEnergy, 0.0, 0.0, baryonP );

        for ( int j = 0; j <= 45; ++j ) {
            const double theta = j * EvtConst::pi / 45.0;
            EvtVector4R p4Lepton(
                std::sqrt( pstar * pstar + leptonMass * leptonMass ), 0.0,
                pstar * std::sin( theta ), pstar * std::cos( theta ) );
            EvtVector4R p4Neutrino( pstar, 0.0, -pstar * std::sin( theta ),
                                    -pstar * std::cos( theta ) );

            if ( i != nQ2Steps ) {
                p4Lepton = boostTo( p4Lepton, wBoost );
                p4Neutrino = boostTo( p4Neutrino, wBoost );
            }

            baryon->init( getDaug( 0 ), p4Baryon );
            lepton->init( getDaug( 1 ), p4Lepton );
            neutrino->init( getDaug( 2 ), p4Neutrino );

            calcAmp( *diracParent, amp );

            // The parent can be polarized by an upstream decay. Bound the
            // largest possible spin-state probability, not only the
            // unpolarized spin average.
            const double prob = maxParentSpinProb( amp.getSpinDensity() );
            if ( prob > maxProb )
                maxProb = prob;
        }
    }

    setProbMax( maxProb * 1.1 );
    diracParent->deleteDaughters();
}

void EvtSHD::decay( EvtParticle* parent )
{
    parent->initializePhaseSpace( getNDaug(), getDaugs() );
    calcAmp( *parent, m_amp2 );
}

EvtSHD::FormFactors EvtSHD::formFactors( const EvtParticle& baryon,
                                         const double q2 ) const
{
    if ( m_ffSource == FormFactorSource::LQCD ) {
        const double tcut = lqcdTcut();

        return { lqcdZExpansion( LQCD_AF1, q2, tcut ),
                 lqcdZExpansion( LQCD_AF2, q2, tcut ),
                 lqcdZExpansion( LQCD_AF3, q2, tcut ),
                 lqcdZExpansion( LQCD_AG1, q2, tcut ),
                 lqcdZExpansion( LQCD_AG2, q2, tcut ),
                 lqcdZExpansion( LQCD_AG3, q2, tcut ),
                 EvtPDL::getMeanMass( getParentId() ) };
    }

    return { 1.0, m_f2f1, 0.0, m_g1f1, 0.0, 0.0, baryon.mass() };
}

void EvtSHD::calcAmp( const EvtParticle& parent, EvtAmp& amp ) const
{
    const EvtParticle* baryon = parent.getDaug( 0 );
    const EvtParticle* lepton = parent.getDaug( 1 );
    const EvtParticle* neutrino = parent.getDaug( 2 );

    const EvtVector4R qVec = lepton->getP4() + neutrino->getP4();
    const double q2 = qVec.mass2();
    const FormFactors ff = formFactors( *baryon, q2 );

    const std::array<double, 4> qcov = { qVec.get( 0 ), -qVec.get( 1 ),
                                         -qVec.get( 2 ), -qVec.get( 3 ) };
    EvtGammaMatrix isigq[4];
    for ( int mu = 0; mu < 4; ++mu ) {
        for ( int nu = 0; nu < 4; ++nu ) {
            if ( nu == mu ) {
                continue;
            }
            isigq[mu] += EvtComplex( 0.0, 1.0 ) *
                         EvtGammaMatrix::sigmaUpper( mu, nu ) *
                         EvtComplex( qcov[nu], 0.0 );
        }
    }

    const std::array<double, 4> qcontra = { qVec.get( 0 ), qVec.get( 1 ),
                                            qVec.get( 2 ), qVec.get( 3 ) };

    static const EvtId EM = EvtPDL::getId( "e-" );
    static const EvtId MUM = EvtPDL::getId( "mu-" );
    static const EvtId TAUM = EvtPDL::getId( "tau-" );
    const bool isAntiLepton = ( lepton->getId() != EM && lepton->getId() != MUM &&
                                lepton->getId() != TAUM );

    const EvtDiracSpinor snu = neutrino->spParentNeutrino();
    EvtVector4C leptonic[2];
    for ( int s3 = 0; s3 < 2; ++s3 ) {
        if ( isAntiLepton ) {
            leptonic[s3] = EvtLeptonVACurrent( snu, lepton->spParent( s3 ) );
        } else {
            leptonic[s3] = EvtLeptonVACurrent( lepton->spParent( s3 ), snu );
        }
    }

    const EvtGammaMatrix& g0 = EvtGammaMatrix::g0();
    const EvtGammaMatrix& g5 = EvtGammaMatrix::g5();
    const EvtGammaMatrix& unit = EvtGammaMatrix::id();

    // EvtGen's anti-Dirac spinor convention needs the gamma_mu vector
    // bilinear sign used in the built-in semileptonic baryon current.
    const bool isAntiHyperon = EvtPDL::getStdHep( parent.getId() ) < 0;
    const double vectorSign = isAntiHyperon ? -1.0 : 1.0;

    EvtVector4C hadronic[2][2];
    for ( int s1 = 0; s1 < 2; ++s1 ) {
        const EvtDiracSpinor si = parent.sp( s1 );
        for ( int s2 = 0; s2 < 2; ++s2 ) {
            const EvtDiracSpinor sf = baryon->spParent( s2 );
            const EvtVector4C vectorCurrent = EvtLeptonVCurrent( sf, si );

            EvtVector4C hadronicMu;
            for ( int mu = 0; mu < 4; ++mu ) {
                const EvtComplex HV1 = vectorSign * ff.f1 *
                                       vectorCurrent.get( mu );
                const EvtComplex HA1 =
                    -ff.g1 *
                    ( sf * ( ( g0 * ( EvtGammaMatrix::g( mu ) * g5 ) ) * si ) );
                const EvtComplex HT2 = ( -ff.f2 / ff.massScale ) *
                                       ( sf * ( ( g0 * isigq[mu] ) * si ) );
                const EvtComplex HTA2 = ( ff.g2 / ff.massScale ) *
                                        ( sf *
                                          ( ( g0 * isigq[mu] ) * ( g5 * si ) ) );
                const EvtComplex HS3 = ( ff.f3 / ff.massScale ) * qcontra[mu] *
                                       ( sf * ( ( g0 * unit ) * si ) );
                const EvtComplex HPS3 = ( -ff.g3 / ff.massScale ) * qcontra[mu] *
                                        ( sf * ( ( g0 * g5 ) * si ) );

                hadronicMu.set( mu, HV1 + HA1 + HT2 + HTA2 + HS3 + HPS3 );
            }

            hadronic[s1][s2] = hadronicMu;
        }
    }

    for ( int s1 = 0; s1 < 2; ++s1 ) {
        for ( int s2 = 0; s2 < 2; ++s2 ) {
            for ( int s3 = 0; s3 < 2; ++s3 ) {
                const EvtComplex matrixElement = hadronic[s1][s2] * leptonic[s3];
                amp.vertex( s1, s2, s3, matrixElement );
            }
        }
    }
}
