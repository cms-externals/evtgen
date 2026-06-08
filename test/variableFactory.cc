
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

#include "variableFactory.hh"

#include "variableUtils.hh"

#include "EvtGenBase/EvtConst.hh"
#include "EvtGenBase/EvtKine.hh"

#include <cmath>
#include <iostream>

VariableFactory::VariableFactory( const TestConfig& config,
                                  FilterFunc filterFunction ) :
    m_config( config ),
    m_filterFunction( filterFunction ),
    m_calculators( createCalculators() )
{
}

using namespace EvtGenTest;

double VariableFactory::getValue( const EvtParticle* parent,
                                  const std::string& varName, const int d1,
                                  const int d2 ) const
{
    const VariableContext ctx = createContext( parent, varName, d1, d2 );

    if ( !ctx.parent ) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    auto it = m_calculators.find( ctx.baseName );
    if ( it == m_calculators.end() ) {
        std::cerr << "Warning: Variable '" << ctx.baseName << "' not found!"
                  << std::endl;
        return std::numeric_limits<double>::quiet_NaN();
    }

    return it->second( ctx );
}

VariableContext VariableFactory::createContext( const EvtParticle* parent,
                                                const std::string& varName,
                                                const int d1, const int d2 ) const
{
    VariableContext ctx;

    const EvtParticle* selectedParent = parent;
    ctx.baseName = varName;
    ctx.d1 = d1;
    ctx.d2 = d2;

    // Handle "_daugX" suffix
    std::size_t pos = varName.find( "_daug" );
    if ( pos != std::string::npos ) {
        // Get raw index from "_daugX" suffix
        std::size_t rawIdx = std::stoul( varName.substr( pos + 5 ) );

        // Check if parent exists and if raw index is in the valid range
        if ( parent && rawIdx > 0 && rawIdx <= parent->getNDaug() ) {
            selectedParent = parent->getDaug( static_cast<int>( rawIdx - 1 ) );
        } else {
            std::string errorMsg = "Invalid variable access: ";
            if ( !parent ) {
                errorMsg += "Parent particle is null for '" + varName + "'.";
            } else {
                errorMsg += "Index '_daug" + std::to_string( rawIdx ) +
                            "' is out of range. Parent particle has only " +
                            std::to_string( parent->getNDaug() ) + " children.";
            }

            throw std::out_of_range( errorMsg );
        }

        ctx.baseName = varName.substr( 0, pos );
    }

    if ( !selectedParent ) {
        return ctx;
    }

    ctx.parent = selectedParent;
    int nChild = selectedParent->getNDaug();

    // Safe child extraction helper
    auto getD = [&]( int idx )
    {
        return ( idx > 0 && idx <= nChild ) ? selectedParent->getDaug( idx - 1 )
                                            : nullptr;
    };

    ctx.part1 = getD( ctx.d1 );
    ctx.part2 = getD( ctx.d2 );

    if ( nChild == 3 && ctx.d1 != ctx.d2 ) {
        // If we have 3 children, find the one that ISN'T d1 or d2
        for ( int i = 1; i <= 3; ++i ) {
            if ( i != ctx.d1 && i != ctx.d2 ) {
                ctx.part3 = selectedParent->getDaug( i - 1 );
                break;
            }
        }
    } else {
        // Default to the last child for 4+ body decays
        ctx.part3 = getD( nChild );
    }

    // Pre-cache momenta
    if ( ctx.part1 ) {
        ctx.p1 = ctx.part1->getP4();
        ctx.p1_lab = ctx.part1->getP4Lab();
        ctx.p1_lab_beforeFSR = ctx.part1->getP4LabBeforeFSR();
    }
    if ( ctx.part2 ) {
        ctx.p2 = ctx.part2->getP4();
        ctx.p2_lab = ctx.part2->getP4Lab();
        ctx.p2_lab_beforeFSR = ctx.part2->getP4LabBeforeFSR();
    }
    if ( ctx.part3 ) {
        ctx.p3 = ctx.part3->getP4();
        ctx.p3_lab = ctx.part3->getP4Lab();
        ctx.p3_lab_beforeFSR = ctx.part3->getP4LabBeforeFSR();
    }

    return ctx;
}

std::unordered_map<std::string, VariableFactory::VarCalculator>
VariableFactory::createCalculators()
{
    std::unordered_map<std::string, VarCalculator> calculators;

    // Registration of all variables

    // --- Identifiers and Topology ---

    // Helper: Returns p1 if it exists, otherwise the parent
    auto getTarget = []( const VariableContext& ctx ) -> const EvtParticle*
    { return ctx.part1 ? ctx.part1 : ctx.parent; };

    calculators["prob"] = []( const VariableContext& ctx )
    {
        const double* dProb{ ctx.parent->decayProb() };
        return ( dProb ) ? *dProb : std::numeric_limits<double>::quiet_NaN();
    };

    calculators["id"] = [getTarget]( const VariableContext& ctx )
    { return static_cast<double>( getTarget( ctx )->getPDGId() ); };

    calculators["channel"] = [getTarget]( const VariableContext& ctx )
    { return static_cast<double>( getTarget( ctx )->getChannel() ); };

    calculators["decayWeight"] = [this, getTarget]( const VariableContext& ctx )
    { return getTarget( ctx )->getDecayWeight( m_config.tableIndex ); };

    calculators["decayChainWeight"] =
        [this, getTarget]( const VariableContext& ctx )
    {
        return getTarget( ctx )->getDecayChainWeight( m_config.tableIndex,
                                                      m_filterFunction );
    };

    calculators["nDaug"] = []( const VariableContext& ctx )
    { return static_cast<double>( ctx.parent->getNDaug() ); };

    calculators["particleType"] = [getTarget]( const VariableContext& ctx )
    {
        return static_cast<double>(
            Utils::getPartGroup( getTarget( ctx )->getPDGId() ) );
    };

    calculators["lifetime"] = [getTarget]( const VariableContext& ctx )
    { return Utils::getLifetimePS( getTarget( ctx ) ); };

    calculators["deltaT"] = []( const VariableContext& ctx )
    {
        return ( Utils::getLifetimePS( ctx.part1 ) -
                 Utils::getLifetimePS( ctx.part2 ) );
    };

    calculators["decTime"] = []( const VariableContext& ctx )
    {
        if ( !ctx.part1 || ctx.part1->getNDaug() == 0 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        // Position of the first daughter is the decay vertex of part1
        const EvtVector4R vtxPos = ctx.part1->getDaug( 0 )->get4Pos();
        const double dist = vtxPos.d3mag();
        const double pMag = ctx.p1_lab.d3mag();
        const double mass = ctx.p1_lab.mass();

        if ( pMag > 1e-10 ) {
            // t = (dist * m) / (p * c)
            return ( dist * mass * EvtConst::mmToPicoSeconds ) / pMag;
        }
        return std::numeric_limits<double>::quiet_NaN();
    };

    // --- Kinematics (Momenta & Mass) ---

    calculators["p"] = []( const VariableContext& ctx )
    { return ctx.p1.d3mag(); };

    calculators["pSq"] = []( const VariableContext& ctx )
    { return Utils::d3mag2( ctx.p1 ); };

    calculators["px"] = []( const VariableContext& ctx )
    { return ctx.p1.get( 1 ); };

    calculators["py"] = []( const VariableContext& ctx )
    { return ctx.p1.get( 2 ); };

    calculators["pz"] = []( const VariableContext& ctx )
    { return ctx.p1.get( 3 ); };

    calculators["pSumSq"] = []( const VariableContext& ctx )
    { return ( ctx.p1 + ctx.p2 ).mass2(); };

    calculators["pDiffSq"] = []( const VariableContext& ctx )
    { return ( ctx.p1 - ctx.p2 ).mass2(); };

    calculators["pLab"] = []( const VariableContext& ctx )
    { return ctx.p1_lab.d3mag(); };

    calculators["pLabSq"] = []( const VariableContext& ctx )
    { return Utils::d3mag2( ctx.p1_lab ); };

    calculators["pxLab"] = []( const VariableContext& ctx )
    { return ctx.p1_lab.get( 1 ); };

    calculators["pyLab"] = []( const VariableContext& ctx )
    { return ctx.p1_lab.get( 2 ); };

    calculators["pzLab"] = []( const VariableContext& ctx )
    { return ctx.p1_lab.get( 3 ); };

    calculators["parMass"] = []( const VariableContext& ctx )
    { return ctx.parent->mass(); };

    calculators["mass"] = []( const VariableContext& ctx )
    { return ctx.part2 ? ( ctx.p1 + ctx.p2 ).mass() : ctx.p1.mass(); };

    calculators["massSq"] = []( const VariableContext& ctx )
    { return ctx.part2 ? ( ctx.p1 + ctx.p2 ).mass2() : ctx.p1.mass2(); };

    calculators["mass3"] = []( const VariableContext& ctx )
    { return ( ctx.p1 + ctx.p2 + ctx.p3 ).mass(); };

    calculators["mass3_specified"] = []( const VariableContext& ctx )
    {
        // Invariant mass of 3 children, d1 is first child
        // second child is d1 + 1, d2 is last child
        // Context already has p1_lab (child at index d1-1)
        // We need "middle" (at index d1) and "last" child (at index d2-1)

        // Safety check: ensure the parent actually has these indices
        int nChild = ctx.parent->getNDaug();

        // daug2 is at index d1 (which is (d1-1) + 1)
        const EvtParticle* child2 = ( ctx.d1 >= 0 && ctx.d1 < nChild )
                                      ? ctx.parent->getDaug( ctx.d1 )
                                      : nullptr;

        // daug3 is at index d2-1
        const EvtParticle* child3 = ( ctx.d2 > 0 && ctx.d2 <= nChild )
                                      ? ctx.parent->getDaug( ctx.d2 - 1 )
                                      : nullptr;

        if ( !child2 || !child3 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        return ( ctx.p1_lab + child2->getP4Lab() + child3->getP4Lab() ).mass();
    };

    calculators["E"] = []( const VariableContext& ctx )
    { return ctx.p1_lab.get( 0 ); };

    calculators["E_over_Eparent"] = []( const VariableContext& ctx )
    {
        const double ratio = Utils::getERatio( ctx.part1, ctx.parent );

        // Handle the "_over05" case
        if ( ctx.baseName.find( "_over05" ) != std::string::npos ) {
            // Condition: granddaughter (d2 of d1) energy ratio > 0.5
            const EvtParticle* grandchild = Utils::getGrandChild( ctx.parent, 1,
                                                                  ctx.d2 );
            const EvtParticle* child = ctx.parent->getDaug( 0 );

            const double conditionRatio = Utils::getERatio( grandchild, child );

            if ( std::isnan( conditionRatio ) || conditionRatio <= 0.5 ) {
                return std::numeric_limits<double>::quiet_NaN();
            }
        }

        return ratio;
    };

    // Map the over05 to the same logic
    calculators["E_over_Eparent_over05"] = calculators["E_over_Eparent"];

    calculators["totE_over_Mparent"] = []( const VariableContext& ctx )
    {
        const double mParent = ctx.parent->mass();
        if ( mParent <= 1e-10 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        // Energy of p1 + p2 in lab frame
        const double totalE = ctx.p1_lab.get( 0 ) + ctx.p2_lab.get( 0 );
        return totalE / mParent;
    };

    // --- Angular Variables & Helicity ---

    calculators["cosTheta"] = []( const VariableContext& ctx )
    {
        const double pMag = ctx.p1_lab.d3mag();
        return ( pMag > 1e-10 ) ? ( ctx.p1_lab.get( 3 ) / pMag )
                                : std::numeric_limits<double>::quiet_NaN();
    };

    calculators["cosTheta3"] = []( const VariableContext& ctx )
    {
        const EvtVector4R p123 = ctx.p1 + ctx.p2 + ctx.p3;
        const double pMag = p123.d3mag();

        // Use a small epsilon to avoid division by near-zero
        if ( pMag > 1e-10 ) {
            double cosTheta = p123.get( 3 ) / pMag;

            // Safety: ensure precision errors don't exceed boundaries
            return std::max( -1.0, std::min( cosTheta, 1.0 ) );
        }

        return std::numeric_limits<double>::quiet_NaN();
    };

    calculators["phi"] = []( const VariableContext& ctx )
    { return Utils::phi( ctx.p1_lab ) * EvtConst::radToDegrees; };

    calculators["pseudoRapidity"] = []( const VariableContext& ctx )
    { return Utils::pseudoRapidity( ctx.p1_lab ); };

    calculators["decayangle"] = []( const VariableContext& ctx )
    {
        return Utils::safeACosInDegrees(
            EvtDecayAngle( ctx.parent->getP4(), ctx.p1 + ctx.p2, ctx.p1 ) );
    };

    calculators["decayangle3"] = []( const VariableContext& ctx )
    {
        return Utils::safeACosInDegrees( EvtDecayAngle(
            ctx.parent->getP4(), ctx.p1 + ctx.p2 + ctx.p3, ctx.p1 + ctx.p2 ) );
    };

    calculators["decayangle_BTO4PI"] = []( const VariableContext& ctx )
    {
        return Utils::safeACosInDegrees(
            EvtDecayAngle( ctx.p1 + ctx.p2 + ctx.p3, ctx.p1 + ctx.p2, ctx.p1 ) );
    };

    calculators["cosHel"] = []( const VariableContext& ctx )
    {
        EvtVector4R pRes, pChild;

        if ( ctx.d2 != 0 && ctx.part2 ) {
            // Standard resonance of (d1 + d2)
            pRes = ctx.p1_lab + ctx.p2_lab;
            pChild = ctx.p1_lab;
        } else if ( ctx.part1 && ctx.part1->getNDaug() > 0 ) {
            // Sequential decay d1 -> g1.
            pRes = ctx.p1_lab;
            pChild = ctx.part1->getDaug( 0 )->getP4Lab();
        } else {
            return std::numeric_limits<double>::quiet_NaN();
        }

        // In the resonance's rest frame, the resonance's direction of flight
        // is exactly opposite to the parent's direction.
        return EvtDecayAngle( pChild, pRes, -1 * ctx.parent->getP4Restframe() );
    };

    calculators["cosHelTau"] = []( const VariableContext& ctx )
    {
        if ( !ctx.part1 || !ctx.part3 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        // W momentum = p_tau + p_nu
        const EvtVector4R p_W = ctx.p1_lab + ctx.p3_lab;

        // The pion is the child (index d2) of the child (index d1) of the parent
        const EvtParticle* pion = Utils::getGrandChild( ctx.parent, ctx.d1,
                                                        ctx.d2 );
        if ( !pion ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        // Boost boost the W-momentum into the tau rest frame (ctx.p1_lab)
        // because p_W is currently in the B rest frame.
        return EvtDecayAngle( pion->getP4Lab(), ctx.p1_lab, p_W );
    };

    // This is a helper for the cosHelDiTau variables
    auto diTauLogic = []( const VariableContext& ctx )
    {
        // This is the core 'helicity 1'
        const EvtParticle* pion = Utils::getGrandChild( ctx.parent, ctx.d1,
                                                        ctx.d2 );
        if ( !pion ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        double hel1 = EvtDecayAngle( pion->getP4Lab(), ctx.part1->getP4Lab(),
                                     ctx.parent->getP4Lab() );

        // Handle the _over05 and _under05 cases
        if ( ctx.baseName.find( "_over05" ) != std::string::npos ||
             ctx.baseName.find( "_under05" ) != std::string::npos ) {
            const EvtParticle* pionOther = Utils::getGrandChild( ctx.parent, 1,
                                                                 ctx.d2 );

            if ( !pionOther ) {
                return std::numeric_limits<double>::quiet_NaN();
            }

            double helOther = EvtDecayAngle( pionOther->getP4Lab(),
                                             ctx.parent->getDaug( 0 )->getP4Lab(),
                                             ctx.parent->getP4Lab() );

            if ( ctx.baseName.find( "_over05" ) != std::string::npos &&
                 helOther <= 0.5 ) {
                return std::numeric_limits<double>::quiet_NaN();
            }
            if ( ctx.baseName.find( "_under05" ) != std::string::npos &&
                 helOther >= -0.5 ) {
                return std::numeric_limits<double>::quiet_NaN();
            }
        }

        return hel1;
    };

    calculators["cosHelDiTau"] = diTauLogic;
    calculators["cosHelDiTau_over05"] = diTauLogic;
    calculators["cosHelDiTau_under05"] = diTauLogic;

    // Helper for acoplanarity angle variables
    auto calcAcoplanarity = []( const VariableContext& ctx )
    {
        const int nChild = ctx.parent->getNDaug();
        if ( nChild < 2 || nChild > 4 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        // Standard 4-momentum vectors for the two decay planes
        std::vector<EvtVector4R> p( 4 );

        // Helper to safely get p4 of a child or grandchild boosted to child frame
        auto getVec = [&]( int cIdx, int gIdx ) -> EvtVector4R
        {
            const EvtParticle* child = ctx.parent->getDaug( cIdx );
            if ( !child ) {
                return {};
            }
            // If gIdx is negative, we want the child itself.
            // Otherwise, we want the grandchild boosted to the child's rest frame.
            if ( gIdx < 0 ) {
                return child->getP4();
            }
            if ( gIdx >= (int)child->getNDaug() ) {
                return {};
            }
            return boostTo( child->getDaug( gIdx )->getP4(), child->getP4(),
                            true );
        };

        if ( nChild == 2 ) {
            p[0] = getVec( 0, 0 );
            p[1] = getVec( 0, 1 );
            p[2] = getVec( 1, 0 );
            p[3] = getVec( 1, 1 );
        } else if ( nChild == 3 ) {
            p[0] = getVec( 0, 0 );
            p[1] = getVec( 0, 1 );
            p[2] = getVec( 1, -1 );
            p[3] = getVec( 2, -1 );
        } else if ( nChild == 4 ) {
            p[0] = getVec( 0, -1 );
            p[1] = getVec( 1, -1 );
            p[2] = getVec( 2, -1 );
            p[3] = getVec( 3, -1 );
        }

        // Validity check: EvtVector4R defaults to zero;
        // check if any mass is zero (invalid for this calc)
        for ( const auto& v : p ) {
            if ( v.get( 0 ) <= 0 ) {
                return std::numeric_limits<double>::quiet_NaN();
            }
        }

        return EvtDecayAngleChi( ctx.parent->getP4(), p[0], p[1], p[2], p[3] );
    };

    calculators["cosAcoplanarityAngle"] =
        [calcAcoplanarity]( const VariableContext& ctx )
    { return std::cos( calcAcoplanarity( ctx ) ); };

    calculators["acoplanarityAngle"] =
        [calcAcoplanarity]( const VariableContext& ctx )
    { return calcAcoplanarity( ctx ) * EvtConst::radToDegrees; };

    calculators["chi"] = calculators["acoplanarityAngle"];

    // --- Dalitz & Specialized Resonance Variables ---

    calculators["mPrime"] = []( const VariableContext& ctx )
    {
        if ( !ctx.part1 || !ctx.part2 || !ctx.part3 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        return Utils::mPrimeDalitz( ctx.p1, ctx.p2, ctx.p3, ctx.parent->getP4() );
    };

    calculators["thetaPrime"] = []( const VariableContext& ctx )
    {
        if ( !ctx.part1 || !ctx.part2 || !ctx.part3 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        return Utils::thetaPrimeDalitz( ctx.p1, ctx.p2, ctx.p3,
                                        ctx.parent->getP4() );
    };

    calculators["cosThetaResNorm"] = []( const VariableContext& ctx )
    {
        const EvtParticle* res = ctx.parent->getDaug( 0 );
        const EvtParticle* bac = ( ctx.parent->getNDaug() > 1 )
                                   ? ctx.parent->getDaug( 1 )
                                   : nullptr;

        if ( !res || !bac || res->getNDaug() < 3 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        // Covariant calculation: Angle of bachelor (p4) relative to
        // the normal of the plane formed by children 1 and 3 in the resonance frame.
        return EvtDecayPlaneNormalAngle( bac->getP4Lab(), res->getP4Lab(),
                                         res->getDaug( 0 )->getP4Lab(),
                                         res->getDaug( 2 )->getP4Lab() );
    };

    calculators["cosBetaRes"] = []( const VariableContext& ctx )
    {
        // Need at least 3 daughters: p1, p2, p3
        if ( ctx.parent->getNDaug() < 3 ) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        const EvtVector4R p1_lab = ctx.parent->getDaug( 0 )->getP4Lab();
        const EvtVector4R p2_lab = ctx.parent->getDaug( 1 )->getP4Lab();
        const EvtVector4R p3_lab = ctx.parent->getDaug( 2 )->getP4Lab();

        // Boost p1 and p3 into the (p1+p2) rest frame
        return EvtDecayAngle( p1_lab, p1_lab + p2_lab, -1 * p3_lab );
    };

    // --- Final State Radiation (FSR) ---

    calculators["nFSRPhotons"] = [this]( const VariableContext& ctx )
    {
        return Utils::countFSRphotons( ctx.parent, m_config.FSRminEnergy,
                                       m_config.FSRminDeltaR );
    };

    calculators["totalFSREnergy"] = [this]( const VariableContext& ctx )
    {
        return Utils::sumFSRenergy( ctx.parent, m_config.FSRminEnergy,
                                    m_config.FSRminDeltaR );
    };

    calculators["minFSREnergy"] = [this]( const VariableContext& ctx )
    {
        return Utils::minFSRenergy( ctx.parent, m_config.FSRminEnergy,
                                    m_config.FSRminDeltaR );
    };

    calculators["maxFSREnergy"] = [this]( const VariableContext& ctx )
    {
        return Utils::maxFSRenergy( ctx.parent, m_config.FSRminEnergy,
                                    m_config.FSRminDeltaR );
    };

    calculators["decAxisDeltaPhi"] = []( const VariableContext& ctx )
    {
        double dphi = Utils::phi_mpi_pi( Utils::phi( ctx.p1_lab ) -
                                         Utils::phi( ctx.p2_lab_beforeFSR ) );
        if ( std::abs( dphi ) > EvtConst::pi / 2.0 ) {
            // This effectively shifts the angle by pi if it's in the back hemisphere
            dphi = Utils::phi_mpi_pi( dphi - EvtConst::pi );
        }
        return dphi * EvtConst::radToDegrees;
    };

    calculators["decAxisDeltaEta"] = []( const VariableContext& ctx )
    {
        return Utils::pseudoRapidity( ctx.p1_lab ) -
               Utils::pseudoRapidity( ctx.p2_lab_beforeFSR );
    };

    calculators["decAxisDeltaR"] = []( const VariableContext& ctx )
    { return Utils::photonDeltaREtaPhi( ctx.p2_lab_beforeFSR, ctx.p1_lab ); };

    calculators["openingAngle"] = []( const VariableContext& ctx )
    {
        return Utils::getOpeningAngle( ctx.p1, ctx.p2, ctx.parent->getP4(),
                                       false );
    };

    calculators["openingAngleDecAxis"] = []( const VariableContext& ctx )
    {
        return Utils::getOpeningAngle( ctx.p1, ctx.p2_lab_beforeFSR,
                                       ctx.parent->getP4(), false );
    };

    calculators["openingAngleDeadCone"] = []( const VariableContext& ctx ) {
        return Utils::getOpeningAngle( ctx.p1, ctx.p2, ctx.parent->getP4(), true );
    };

    calculators["openingAngleDecAxisDeadCone"] = []( const VariableContext& ctx )
    {
        return Utils::getOpeningAngle( ctx.p1, ctx.p2_lab_beforeFSR,
                                       ctx.parent->getP4(), true );
    };

    // Automatically create "abs" versions for everything currently in the map
    // This adds |var| for every variable registered above
    std::unordered_map<std::string, VarCalculator> absCalculators;
    for ( const auto& [name, func] : calculators ) {
        if ( name.empty() ) {
            continue;
        }

        // Create the capitalized version: e.g., "p" -> "P", "cosTheta" -> "CosTheta"
        std::string capName = name;
        capName[0] = std::toupper( static_cast<unsigned char>( capName[0] ) );

        absCalculators["abs" + capName] = [func]( const VariableContext& ctx )
        { return std::abs( func( ctx ) ); };
    }
    calculators.insert( absCalculators.begin(), absCalculators.end() );

    return calculators;
}
