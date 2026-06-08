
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

#include "EvtGenBase/EvtDecayTable.hh"

#include "EvtGenBase/EvtDecayBase.hh"
#include "EvtGenBase/EvtDecayHash.hh"
#include "EvtGenBase/EvtExtGeneratorCommandsTable.hh"
#include "EvtGenBase/EvtModel.hh"
#include "EvtGenBase/EvtModelAlias.hh"
#include "EvtGenBase/EvtPDL.hh"
#include "EvtGenBase/EvtParser.hh"
#include "EvtGenBase/EvtParserXml.hh"
#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtRadCorr.hh"
#include "EvtGenBase/EvtRandom.hh"
#include "EvtGenBase/EvtReport.hh"
#include "EvtGenBase/EvtSymTable.hh"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

using std::endl;
using std::fstream;
using std::ifstream;

EvtDecayTable& EvtDecayTable::getInstance()
{
    static thread_local EvtDecayTable theDecayTable;

    return theDecayTable;
}

std::size_t EvtDecayTable::getNMode( const std::size_t ipar,
                                     const std::size_t tableIndex ) const
{
    assert( ipar < EvtPDL::entries() );
    assert( tableIndex < getNDecayTables() );

    return m_decayTables[tableIndex][ipar].getNMode();
}

EvtDecayBase* EvtDecayTable::getDecay( const std::size_t ipar,
                                       const std::size_t imode,
                                       const std::size_t tableIndex )
{
    assert( tableIndex < getNDecayTables() );
    assert( ipar < EvtPDL::entries() );
    assert( imode < m_decayTables[tableIndex][ipar].getNMode() );

    return m_decayTables[tableIndex][ipar].getDecayModel( imode );
}

void EvtDecayTable::printSummary( const std::size_t tableIndex ) const
{
    assert( tableIndex < getNDecayTables() );

    for ( std::size_t i = 0; i < EvtPDL::entries(); i++ ) {
        m_decayTables[tableIndex][i].printSummary();
    }
}

EvtDecayBase* EvtDecayTable::getDecayFunc( EvtParticle* particle,
                                           const std::size_t tableIndex )
{
    assert( tableIndex < getNDecayTables() );

    const std::size_t partnum = particle->getId().getAlias();

    if ( m_decayTables[tableIndex][partnum].getNMode() == 0 ) {
        return nullptr;
    }

    return m_decayTables[tableIndex][partnum].getDecayModel( particle );
}

void EvtDecayTable::readDecayFileArray( const std::vector<std::string>& dec_names,
                                        const bool verbose )
{
    if ( getNDecayTables() < dec_names.size() ) {
        m_decayTables.resize( dec_names.size() );
    }

    for ( std::size_t i = 0; i < dec_names.size(); i++ ) {
        readDecayFile( dec_names[i], verbose, i );
    }
}

void EvtDecayTable::readDecayFile( const std::string& dec_name,
                                   const bool verbose,
                                   const std::size_t tableIndex )
{
    if ( m_decayTables[tableIndex].size() < EvtPDL::entries() )
        m_decayTables[tableIndex].resize( EvtPDL::entries() );
    EvtGenReport( EVTGEN_INFO, "EvtGen" )
        << "Reading decay table " << dec_name << " with index " << tableIndex
        << endl;
    EvtModel& modelist = EvtModel::instance();
    EvtExtGeneratorCommandsTable* extGenCommands =
        EvtExtGeneratorCommandsTable::getInstance();
    std::string colon( ":" ), equals( "=" );

    int i;

    EvtGenReport( EVTGEN_INFO, "EvtGen" )
        << "In readDecayFile, reading:" << dec_name.c_str() << endl;

    ifstream fin;

    fin.open( dec_name.c_str() );
    if ( !fin ) {
        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
            << "Could not open " << dec_name.c_str() << endl;
    }
    fin.close();

    EvtParser parser;
    parser.read( dec_name );

    int itok;

    int hasend = 0;

    std::string token;

    for ( itok = 0; itok < parser.getNToken(); itok++ ) {
        token = parser.getToken( itok );

        if ( token == "End" )
            hasend = 1;
    }

    if ( !hasend ) {
        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
            << "Could not find an 'End' in " << dec_name.c_str() << endl;
        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
            << "Will terminate execution." << endl;
        ::abort();
    }

    std::string model, parent, sdaug;

    EvtId ipar;

    EvtId daught[MAX_DAUG];
    double brfr;

    int itoken = 0;

    std::vector<EvtModelAlias> modelAliasList;

    do {
        token = parser.getToken( itoken++ );

        //Easy way to turn off final-state radiation.
        if ( token == "noFSR" ) {
            EvtRadCorr::setNeverRadCorr();

            if ( verbose ) {
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "As requested, final-state radiation will be turned off."
                    << endl;
            }
        } else if ( token == "yesFSR" ) {
            EvtRadCorr::setAlwaysRadCorr();

            if ( verbose ) {
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "As requested, final-state radiation will be turned on for all decays."
                    << endl;
            }
        } else if ( token == "normalFSR" ) {
            EvtRadCorr::setNormalRadCorr();

            if ( verbose ) {
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "As requested, final-state radiation will be turned on only when requested."
                    << endl;
            }
        } else if ( token == "noPhotos" ) {
            EvtGenReport( EVTGEN_WARNING, "EvtGen" )
                << "'noPhotos' is deprecated. Use 'noFSR' instead. " << endl;
            EvtRadCorr::setNeverRadCorr();

            if ( verbose ) {
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "As requested, final-state radiation will be turned off."
                    << endl;
            }
        } else if ( token == "yesPhotos" ) {
            EvtGenReport( EVTGEN_WARNING, "EvtGen" )
                << "'yesPhotos' is deprecated. Use 'yesFSR' instead." << endl;
            EvtRadCorr::setAlwaysRadCorr();

            if ( verbose ) {
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << " As requested, final-state radiation will be turned on for all decays."
                    << endl;
            }
        } else if ( token == "normalPhotos" ) {
            EvtGenReport( EVTGEN_WARNING, "EvtGen" )
                << "'normalPhotos' is deprecated. Use 'normalFSR' instead. "
                << endl;
            EvtRadCorr::setNormalRadCorr();

            if ( verbose ) {
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "As requested, final-state radiation will be turned on only when requested."
                    << endl;
            }
        } else if ( token == "Alias" ) {
            std::string newname;
            std::string oldname;

            newname = parser.getToken( itoken++ );
            oldname = parser.getToken( itoken++ );

            EvtId id = EvtPDL::getId( oldname );

            if ( id == EvtId( -1, -1 ) ) {
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Unknown particle name:" << oldname.c_str()
                    << " on line " << parser.getLineofToken( itoken ) << endl;
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Will terminate execution!" << endl;
                ::abort();
            }

            EvtPDL::alias( id, newname );
            if ( m_decayTables[tableIndex].size() < EvtPDL::entries() )
                m_decayTables[tableIndex].resize( EvtPDL::entries() );

        } else if ( token == "ModelAlias" ) {
            std::vector<std::string> modelArgList;

            std::string aliasName = parser.getToken( itoken++ );
            std::string modelName = parser.getToken( itoken++ );

            std::string nameTemp;
            do {
                nameTemp = parser.getToken( itoken++ );
                if ( nameTemp != ";" ) {
                    modelArgList.push_back( nameTemp );
                }
            } while ( nameTemp != ";" );
            EvtModelAlias newAlias( aliasName, modelName, modelArgList );
            modelAliasList.push_back( newAlias );
        } else if ( token == "ChargeConj" ) {
            std::string aname;
            std::string abarname;

            aname = parser.getToken( itoken++ );
            abarname = parser.getToken( itoken++ );

            EvtId a = EvtPDL::getId( aname );
            EvtId abar = EvtPDL::getId( abarname );

            if ( a == EvtId( -1, -1 ) ) {
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Unknown particle name:" << aname.c_str() << " on line "
                    << parser.getLineofToken( itoken ) << endl;
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Will terminate execution!" << endl;
                ::abort();
            }

            if ( abar == EvtId( -1, -1 ) ) {
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Unknown particle name:" << abarname.c_str()
                    << " on line " << parser.getLineofToken( itoken ) << endl;
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Will terminate execution!" << endl;
                ::abort();
            }

            EvtPDL::aliasChgConj( a, abar );

        } else if ( token == "JetSetPar" ) {
            // Check if any old Pythia 6 commands are present
            std::string pythiaCommand = parser.getToken( itoken++ );

            Command command;

            // The old command format is NAME(INT)=VALUE
            int i1 = pythiaCommand.find_first_of( "(" );
            int i2 = pythiaCommand.find_first_of( ")" );
            int i3 = pythiaCommand.find_first_of( "=" );

            std::string pythiaModule = pythiaCommand.substr( 0, i1 );
            std::string pythiaParam = pythiaCommand.substr( i1 + 1, i2 - i1 - 1 );
            std::string pythiaValue = pythiaCommand.substr( i3 + 1 );

            command["MODULE"] = pythiaModule;
            command["PARAM"] = pythiaParam;
            command["VALUE"] = pythiaValue;

            command["GENERATOR"] = "Both";
            command["VERSION"] = "PYTHIA6";

            extGenCommands->addCommand( "PYTHIA", command );

        } else if ( modelist.isCommand( token ) ) {
            std::string cnfgstr;

            cnfgstr = parser.getToken( itoken++ );

            modelist.storeCommand( token, cnfgstr );

        } else if ( token == "PythiaGenericParam" ||
                    token == "PythiaAliasParam" || token == "PythiaBothParam" ) {
            // Read in any Pythia 8 commands, which will be of the form
            // pythia<type>Param module:param=value, with no spaces in the parameter
            // string! Here, <type> specifies whether the command is for generic
            // decays, alias decays, or both.

            // Pythia 6 commands will be defined by the old JetSetPar command
            // name, which is handled by the modelist.isCommand() statement above.

            std::string pythiaCommand = parser.getToken( itoken++ );
            std::string pythiaModule( "" ), pythiaParam( "" ), pythiaValue( "" );

            // Separate out the string into the 3 sections using the delimiters
            // ":" and "=".

            std::vector<std::string> pComVect1 =
                this->splitString( pythiaCommand, colon );

            if ( pComVect1.size() == 2 ) {
                pythiaModule = pComVect1[0];

                std::string pCom2 = pComVect1[1];

                std::vector<std::string> pComVect2 = this->splitString( pCom2,
                                                                        equals );

                if ( pComVect2.size() == 2 ) {
                    pythiaParam = pComVect2[0];
                    pythiaValue = pComVect2[1];
                }
            }

            // Define the Pythia 8 command and pass it to the external generator
            // command list.
            Command command;
            if ( token == "PythiaGenericParam" ) {
                command["GENERATOR"] = "Generic";
            } else if ( token == "PythiaAliasParam" ) {
                command["GENERATOR"] = "Alias";
            } else {
                command["GENERATOR"] = "Both";
            }

            command["MODULE"] = pythiaModule;
            command["PARAM"] = pythiaParam;
            command["VALUE"] = pythiaValue;

            command["VERSION"] = "PYTHIA8";
            extGenCommands->addCommand( "PYTHIA", command );

        } else if ( token == "CDecay" ) {
            std::string name;

            name = parser.getToken( itoken++ );
            ipar = EvtPDL::getId( name );

            if ( ipar == EvtId( -1, -1 ) ) {
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Unknown particle name:" << name.c_str() << " on line "
                    << parser.getLineofToken( itoken - 1 ) << endl;
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Will terminate execution!" << endl;
                ::abort();
            }

            EvtId cipar = EvtPDL::chargeConj( ipar );

            if ( m_decayTables[tableIndex][ipar.getAlias()].getNMode() != 0 ) {
                if ( verbose )
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Redefined decay of " << name.c_str() << " in CDecay"
                        << endl;

                m_decayTables[tableIndex][ipar.getAlias()].removeDecay();
            }

            //take contents of cipar and conjugate and store in ipar
            m_decayTables[tableIndex][ipar.getAlias()].makeChargeConj(
                &m_decayTables[tableIndex][cipar.getAlias()] );

        } else if ( token == "Define" ) {
            std::string name;

            name = parser.getToken( itoken++ );
            //      value=atof(parser.getToken(itoken++).c_str());

            EvtSymTable::define( name, parser.getToken( itoken++ ) );

            //New code Lange April 10, 2001 - allow the user
            //to change particle definitions of EXISTING
            //particles on the fly
        } else if ( token == "Particle" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            if ( verbose )
                EvtGenReport( EVTGEN_INFO, "EvtGen" ) << pname.c_str() << endl;
            //There should be at least the mass
            double newMass = atof( parser.getToken( itoken++ ).c_str() );
            EvtId thisPart = EvtPDL::getId( pname );
            double newWidth = EvtPDL::getMeanMass( thisPart );
            if ( parser.getNToken() > 3 )
                newWidth = atof( parser.getToken( itoken++ ).c_str() );

            //Now make the change!
            EvtPDL::reSetMass( thisPart, newMass );
            EvtPDL::reSetWidth( thisPart, newWidth );

            if ( verbose )
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "Changing particle properties of " << pname.c_str()
                    << " Mass=" << newMass << " Width=" << newWidth << endl;

        } else if ( token == "ChangeMassMin" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            double tmass = atof( parser.getToken( itoken++ ).c_str() );

            EvtId thisPart = EvtPDL::getId( pname );
            EvtPDL::reSetMassMin( thisPart, tmass );
            if ( verbose )
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Refined minimum mass for "
                    << EvtPDL::name( thisPart ).c_str() << " to be " << tmass
                    << endl;

        } else if ( token == "ChangeMassMax" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            double tmass = atof( parser.getToken( itoken++ ).c_str() );
            EvtId thisPart = EvtPDL::getId( pname );
            EvtPDL::reSetMassMax( thisPart, tmass );
            if ( verbose )
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Refined maximum mass for "
                    << EvtPDL::name( thisPart ).c_str() << " to be " << tmass
                    << endl;

        } else if ( token == "IncludeBirthFactor" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            bool yesno = false;
            if ( parser.getToken( itoken++ ) == "yes" )
                yesno = true;
            EvtId thisPart = EvtPDL::getId( pname );
            EvtPDL::includeBirthFactor( thisPart, yesno );
            if ( verbose ) {
                if ( yesno )
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Include birth factor for "
                        << EvtPDL::name( thisPart ).c_str() << endl;
                if ( !yesno )
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "No longer include birth factor for "
                        << EvtPDL::name( thisPart ).c_str() << endl;
            }

        } else if ( token == "IncludeDecayFactor" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            bool yesno = false;
            if ( parser.getToken( itoken++ ) == "yes" )
                yesno = true;
            EvtId thisPart = EvtPDL::getId( pname );
            EvtPDL::includeDecayFactor( thisPart, yesno );
            if ( verbose ) {
                if ( yesno )
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Include decay factor for "
                        << EvtPDL::name( thisPart ).c_str() << endl;
                if ( !yesno )
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "No longer include decay factor for "
                        << EvtPDL::name( thisPart ).c_str() << endl;
            }
        } else if ( token == "LSNONRELBW" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            EvtId thisPart = EvtPDL::getId( pname );
            std::string tstr = "NONRELBW";
            EvtPDL::changeLS( thisPart, tstr );
            if ( verbose )
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Change lineshape to non-rel BW for "
                    << EvtPDL::name( thisPart ).c_str() << endl;
        } else if ( token == "LSFLAT" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            EvtId thisPart = EvtPDL::getId( pname );
            std::string tstr = "FLAT";
            EvtPDL::changeLS( thisPart, tstr );
            if ( verbose )
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Change lineshape to flat for "
                    << EvtPDL::name( thisPart ).c_str() << endl;
        } else if ( token == "LSMANYDELTAFUNC" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            EvtId thisPart = EvtPDL::getId( pname );
            std::string tstr = "MANYDELTAFUNC";
            EvtPDL::changeLS( thisPart, tstr );
            if ( verbose )
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Change lineshape to spikes for "
                    << EvtPDL::name( thisPart ).c_str() << endl;

        } else if ( token == "BlattWeisskopf" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            double tnum = atof( parser.getToken( itoken++ ).c_str() );
            EvtId thisPart = EvtPDL::getId( pname );
            EvtPDL::reSetBlatt( thisPart, tnum );
            if ( verbose )
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Redefined Blatt-Weisskopf factor "
                    << EvtPDL::name( thisPart ).c_str() << " to be " << tnum
                    << endl;
        } else if ( token == "BlattWeisskopfBirth" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            double tnum = atof( parser.getToken( itoken++ ).c_str() );
            EvtId thisPart = EvtPDL::getId( pname );
            EvtPDL::reSetBlattBirth( thisPart, tnum );
            if ( verbose )
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Redefined Blatt-Weisskopf birth factor "
                    << EvtPDL::name( thisPart ).c_str() << " to be " << tnum
                    << endl;
        } else if ( token == "SetLineshapePW" ) {
            std::string pname;
            pname = parser.getToken( itoken++ );
            EvtId thisPart = EvtPDL::getId( pname );
            std::string pnameD1 = parser.getToken( itoken++ );
            EvtId thisD1 = EvtPDL::getId( pnameD1 );
            std::string pnameD2 = parser.getToken( itoken++ );
            EvtId thisD2 = EvtPDL::getId( pnameD2 );
            int pw = atoi( parser.getToken( itoken++ ).c_str() );
            if ( verbose )
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Redefined Partial wave for " << pname.c_str() << " to "
                    << pnameD1.c_str() << " " << pnameD2.c_str() << " (" << pw
                    << ")" << endl;
            EvtPDL::setPWForDecay( thisPart, pw, thisD1, thisD2 );
            EvtPDL::setPWForBirthL( thisD1, pw, thisPart, thisD2 );
            EvtPDL::setPWForBirthL( thisD2, pw, thisPart, thisD1 );

        } else if ( token == "Decay" ) {
            std::string temp_fcn_new_model;

            EvtDecayBase* temp_fcn_new;

            double brfrsum = 0.0;

            parent = parser.getToken( itoken++ );
            ipar = EvtPDL::getId( parent );

            if ( ipar == EvtId( -1, -1 ) ) {
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Unknown particle name:" << parent.c_str() << " on line "
                    << parser.getLineofToken( itoken - 1 ) << endl;
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Will terminate execution!" << endl;
                ::abort();
            }

            if ( m_decayTables[tableIndex][ipar.getAlias()].getNMode() != 0 ) {
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Redefined decay of " << parent.c_str() << endl;
                m_decayTables[tableIndex][ipar.getAlias()].removeDecay();
            }

            do {
                token = parser.getToken( itoken++ );

                if ( token != "Enddecay" ) {
                    i = 0;
                    while ( token.c_str()[i++] != 0 ) {
                        if ( isalpha( token.c_str()[i] ) ) {
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Expected to find a branching fraction or Enddecay "
                                << "but found:" << token.c_str() << " on line "
                                << parser.getLineofToken( itoken - 1 ) << endl;
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Possibly to few arguments to model "
                                << "on previous line!" << endl;
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Will terminate execution!" << endl;
                            ::abort();
                        }
                    }

                    brfr = atof( token.c_str() );

                    int isname =
                        EvtPDL::getId( parser.getToken( itoken ) ).getId() >= 0;
                    int ismodel = modelist.isModel( parser.getToken( itoken ) );

                    if ( !( isname || ismodel ) ) {
                        //see if this is an aliased model
                        for ( size_t iAlias = 0; iAlias < modelAliasList.size();
                              iAlias++ ) {
                            if ( modelAliasList[iAlias].matchAlias(
                                     parser.getToken( itoken ) ) ) {
                                ismodel = 2;
                                break;
                            }
                        }
                    }

                    if ( !( isname || ismodel ) ) {
                        EvtGenReport( EVTGEN_INFO, "EvtGen" )
                            << parser.getToken( itoken ).c_str()
                            << " is neither a particle name nor "
                            << "the name of a model. " << endl;
                        EvtGenReport( EVTGEN_INFO, "EvtGen" )
                            << "It was encountered on line "
                            << parser.getLineofToken( itoken )
                            << " of the decay file." << endl;
                        EvtGenReport( EVTGEN_INFO, "EvtGen" )
                            << "Please fix it. Thank you." << endl;
                        EvtGenReport( EVTGEN_INFO, "EvtGen" )
                            << "Be sure to check that the "
                            << "correct case has been used. \n";
                        EvtGenReport( EVTGEN_INFO, "EvtGen" )
                            << "Terminating execution. \n";
                        ::abort();

                        itoken++;
                    }

                    std::size_t n_daugh = 0;

                    while ( EvtPDL::getId( parser.getToken( itoken ) ).getId() >=
                            0 ) {
                        sdaug = parser.getToken( itoken++ );
                        daught[n_daugh++] = EvtPDL::getId( sdaug );
                        if ( daught[n_daugh - 1] == EvtId( -1, -1 ) ) {
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Unknown particle name:" << sdaug.c_str()
                                << " on line "
                                << parser.getLineofToken( itoken ) << endl;
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Will terminate execution!" << endl;
                            ::abort();
                        }
                    }

                    model = parser.getToken( itoken++ );

                    bool fsr = false;
                    bool verboseModel = false;
                    bool summary = false;

                    do {
                        if ( model == "PHOTOS" || model == "FSR" ) {
                            fsr = true;
                            if ( model == "PHOTOS" ) {
                                EvtGenReport( EVTGEN_WARNING, "EvtGen" )
                                    << "'PHOTOS' is deprecated. Use 'FSR' instead. "
                                    << endl;
                            }
                            model = parser.getToken( itoken++ );
                        }
                        if ( model == "VERBOSE" ) {
                            verboseModel = true;
                            model = parser.getToken( itoken++ );
                        }
                        if ( model == "SUMMARY" ) {
                            summary = true;
                            model = parser.getToken( itoken++ );
                        }
                    } while ( model == "PHOTOS" || model == "FSR" ||
                              model == "VERBOSE" || model == "SUMMARY" );

                    //see if this is an aliased model
                    int foundAnAlias = -1;
                    for ( size_t iAlias = 0; iAlias < modelAliasList.size();
                          iAlias++ ) {
                        if ( modelAliasList[iAlias].matchAlias( model ) ) {
                            foundAnAlias = iAlias;
                            break;
                        }
                    }

                    if ( foundAnAlias == -1 ) {
                        if ( !modelist.isModel( model ) ) {
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Expected to find a model name,"
                                << "found:" << model.c_str() << " on line "
                                << parser.getLineofToken( itoken ) << endl;
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Will terminate execution!" << endl;
                            ::abort();
                        }
                    } else {
                        model = modelAliasList[foundAnAlias].getName();
                    }

                    temp_fcn_new_model = model;
                    temp_fcn_new = modelist.getFcn( model );

                    if ( fsr ) {
                        temp_fcn_new->setFSR();
                    }
                    if ( verboseModel ) {
                        temp_fcn_new->setVerbose();
                    }
                    if ( summary ) {
                        temp_fcn_new->setSummary();
                    }

                    std::vector<std::string> temp_fcn_new_args;

                    std::string name;
                    int ierr;

                    if ( foundAnAlias == -1 ) {
                        do {
                            name = parser.getToken( itoken++ );
                            if ( name != ";" ) {
                                temp_fcn_new_args.push_back(
                                    EvtSymTable::get( name, ierr ) );
                                if ( ierr ) {
                                    EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                        << "Reading arguments and found:"
                                        << name.c_str() << " on line:"
                                        << parser.getLineofToken( itoken - 1 )
                                        << endl;
                                    EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                        << "Will terminate execution!" << endl;
                                    ::abort();
                                }
                            }
                            //int isname=EvtPDL::getId(name).getId()>=0;
                            ismodel = modelist.isModel( name );
                            if ( ismodel ) {
                                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                    << "Expected ';' but found:" << name.c_str()
                                    << " on line:"
                                    << parser.getLineofToken( itoken - 1 )
                                    << endl;
                                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                    << "Most probable error is omitted ';'."
                                    << endl;
                                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                    << "Will terminate execution!" << endl;
                                ::abort();
                            }
                        } while ( name != ";" );
                    } else {
                        std::vector<std::string> copyMe =
                            modelAliasList[foundAnAlias].getArgList();
                        temp_fcn_new_args = copyMe;
                        itoken++;
                    }
                    //Found one decay.

                    brfrsum += brfr;

                    temp_fcn_new->saveDecayInfo( ipar, n_daugh, daught,
                                                 temp_fcn_new_args.size(),
                                                 temp_fcn_new_args,
                                                 temp_fcn_new_model, brfr );

                    double massmin = 0.0;

                    //          for (i=0;i<n_daugh;i++){
                    for ( i = 0; i < temp_fcn_new->nRealDaughters(); i++ ) {
                        if ( EvtPDL::getMinMass( daught[i] ) > 0.0001 ) {
                            massmin += EvtPDL::getMinMass( daught[i] );
                        } else {
                            massmin += EvtPDL::getMeanMass( daught[i] );
                        }
                    }

                    // Get the specific decay list for this parent
                    EvtParticleDecayList& decayList =
                        m_decayTables[tableIndex][ipar.getAlias()];

                    decayList.addMode( temp_fcn_new, brfrsum, massmin );

                    std::vector<EvtId> daughterList;
                    for ( std::size_t k = 0; k < n_daugh; k++ ) {
                        daughterList.push_back( daught[k] );
                    }

                    std::string hash = EvtDecayHash::createHash( ipar,
                                                                 daughterList,
                                                                 temp_fcn_new );

                    // Use the new delegation method
                    decayList.storeDecayIndices( hash, tableIndex,
                                                 decayList.getNMode() - 1 );
                }
            } while ( token != "Enddecay" );

            m_decayTables[tableIndex][ipar.getAlias()].finalize();

        }
        // Allow copying of decays from one particle to another; useful
        // in combination with RemoveDecay
        else if ( token == "CopyDecay" ) {
            std::string newname;
            std::string oldname;

            newname = parser.getToken( itoken++ );
            oldname = parser.getToken( itoken++ );

            EvtId newipar = EvtPDL::getId( newname );
            EvtId oldipar = EvtPDL::getId( oldname );

            if ( oldipar == EvtId( -1, -1 ) ) {
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Unknown particle name:" << oldname.c_str()
                    << " on line " << parser.getLineofToken( itoken ) << endl;
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Will terminate execution!" << endl;
                ::abort();
            }
            if ( newipar == EvtId( -1, -1 ) ) {
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Unknown particle name:" << newname.c_str()
                    << " on line " << parser.getLineofToken( itoken ) << endl;
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Will terminate execution!" << endl;
                ::abort();
            }
            if ( m_decayTables[tableIndex][newipar.getAlias()].getNMode() != 0 ) {
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Redefining decay of " << newname << endl;
                m_decayTables[tableIndex][newipar.getAlias()].removeDecay();
            }
            m_decayTables[tableIndex][newipar.getAlias()] =
                m_decayTables[tableIndex][oldipar.getAlias()];
        }
        // Enable decay deletion; intended primarily for aliases
        // Peter Onyisi, March 2008
        else if ( token == "RemoveDecay" ) {
            parent = parser.getToken( itoken++ );
            ipar = EvtPDL::getId( parent );

            if ( ipar == EvtId( -1, -1 ) ) {
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Unknown particle name:" << parent.c_str() << " on line "
                    << parser.getLineofToken( itoken - 1 ) << endl;
                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                    << "Will terminate execution!" << endl;
                ::abort();
            }

            if ( m_decayTables[tableIndex][ipar.getAlias()].getNMode() == 0 ) {
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "No decays to delete for " << parent.c_str() << endl;
            } else {
                EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                    << "Deleting selected decays of " << parent.c_str() << endl;
            }

            do {
                token = parser.getToken( itoken );

                if ( token != "Enddecay" ) {
                    std::size_t n_daugh = 0;
                    while ( EvtPDL::getId( parser.getToken( itoken ) ).getId() >=
                            0 ) {
                        sdaug = parser.getToken( itoken++ );
                        daught[n_daugh++] = EvtPDL::getId( sdaug );
                        if ( daught[n_daugh - 1] == EvtId( -1, -1 ) ) {
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Unknown particle name:" << sdaug.c_str()
                                << " on line "
                                << parser.getLineofToken( itoken ) << endl;
                            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                << "Will terminate execution!" << endl;
                            ::abort();
                        }
                    }
                    token = parser.getToken( itoken );
                    if ( token != ";" ) {
                        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                            << "Expected ';' but found:" << token << " on line:"
                            << parser.getLineofToken( itoken - 1 ) << endl;
                        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                            << "Most probable error is omitted ';'." << endl;
                        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                            << "Will terminate execution!" << endl;
                        ::abort();
                    }
                    token = parser.getToken( itoken++ );
                    EvtDecayBase* temp_fcn_new = modelist.getFcn( "PHSP" );
                    std::vector<std::string> temp_fcn_new_args;
                    std::string temp_fcn_new_model( "PHSP" );
                    temp_fcn_new->saveDecayInfo( ipar, n_daugh, daught, 0,
                                                 temp_fcn_new_args,
                                                 temp_fcn_new_model, 0. );
                    m_decayTables[tableIndex][ipar.getAlias()].removeMode(
                        temp_fcn_new );
                }
            } while ( token != "Enddecay" );
            itoken++;
        } else if ( token != "End" ) {
            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                << "Found unknown command:'" << token.c_str() << "' on line "
                << parser.getLineofToken( itoken ) << endl;
            EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                << "Will terminate execution!" << endl;
            ::abort();
        }

    } while ( ( token != "End" ) && itoken != parser.getNToken() );

    //Now we may need to reset the minimum mass for some particles????

    for ( size_t ii = 0; ii < EvtPDL::entries(); ii++ ) {
        const EvtId temp( ii, ii );
        const std::size_t nModTot = getNMode( ii, tableIndex );
        //no decay modes
        if ( nModTot == 0 ) {
            continue;
        }
        //0 width?
        if ( EvtPDL::getWidth( temp ) < 0.0000001 ) {
            continue;
        }

        double minMass = EvtPDL::getMaxMass( temp );
        for ( std::size_t jj = 0; jj < nModTot; jj++ ) {
            const double tmass =
                m_decayTables[tableIndex][ii].getDecay( jj ).getMassMin();
            if ( tmass < minMass )
                minMass = tmass;
        }
        if ( minMass > EvtPDL::getMinMass( temp ) ) {
            if ( verbose )
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "Given allowed decays, resetting minMass "
                    << EvtPDL::name( temp ).c_str() << " "
                    << EvtPDL::getMinMass( temp ) << " to " << minMass << endl;
            EvtPDL::reSetMassMin( temp, minMass );
        }
    }
}

void EvtDecayTable::readXMLDecayFileArray( const std::vector<std::string>& dec_names,
                                           const bool verbose )
{
    if ( getNDecayTables() < dec_names.size() ) {
        m_decayTables.resize( dec_names.size() );
    }

    for ( std::size_t i = 0; i < dec_names.size(); i++ ) {
        readXMLDecayFile( dec_names[i], verbose, i );
    }
}

void EvtDecayTable::readXMLDecayFile( const std::string& dec_name, bool verbose,
                                      const std::size_t tableIndex )
{
    if ( m_decayTables[tableIndex].size() < EvtPDL::entries() )
        m_decayTables[tableIndex].resize( EvtPDL::entries() );
    EvtModel& modelist = EvtModel::instance();
    EvtExtGeneratorCommandsTable* extGenCommands =
        EvtExtGeneratorCommandsTable::getInstance();

    EvtParserXml parser;
    parser.open( dec_name );

    EvtId ipar;
    std::string decayParent = "";
    double brfrSum = 0.;
    std::vector<EvtModelAlias> modelAliasList;
    bool endReached = false;

    while ( parser.readNextTag() ) {
        //TAGS FOUND UNDER DATA
        if ( parser.getParentTagTitle() == "data" ) {
            if ( parser.getTagTitle() == "photos" ||
                 parser.getTagTitle() == "fsr" ) {
                if ( parser.getTagTitle() == "photos" ) {
                    EvtGenReport( EVTGEN_WARNING, "EvtGen" )
                        << "'photos' is deprecated. Use 'fsr' instead. " << endl;
                }

                std::string usage = parser.readAttribute( "usage" );

                if ( usage == "always" ) {
                    EvtRadCorr::setAlwaysRadCorr();
                    if ( verbose )
                        EvtGenReport( EVTGEN_INFO, "EvtGen" )
                            << "As requested, final-state radiation will be turned on for all decays."
                            << endl;
                } else if ( usage == "never" ) {
                    EvtRadCorr::setNeverRadCorr();
                    if ( verbose )
                        EvtGenReport( EVTGEN_INFO, "EvtGen" )
                            << "As requested, final-state radiation will be turned off."
                            << endl;
                } else {
                    EvtRadCorr::setNormalRadCorr();
                    if ( verbose )
                        EvtGenReport( EVTGEN_INFO, "EvtGen" )
                            << "As requested, final-state radiation will be turned on only when requested."
                            << endl;
                }

            } else if ( parser.getTagTitle() == "alias" ) {
                std::string alias = parser.readAttribute( "name" );
                std::string particle = parser.readAttribute( "particle" );
                checkParticle( particle );
                EvtId id = EvtPDL::getId( particle );

                EvtPDL::alias( id, alias );
                if ( m_decayTables[tableIndex].size() < EvtPDL::entries() )
                    m_decayTables[tableIndex].resize( EvtPDL::entries() );

            } else if ( parser.getTagTitle() == "modelAlias" ) {
                std::vector<std::string> modelArgList;

                std::string alias = parser.readAttribute( "name" );
                std::string model = parser.readAttribute( "model" );
                std::string paramStr = parser.readAttribute( "params" );
                std::istringstream paramStream( paramStr );

                std::string param;

                if ( paramStr == "" ) {
                    EvtDecayBase* fcn = modelist.getFcn( model );
                    int i( 0 );
                    std::string paramName = fcn->getParamName( 0 );
                    while ( paramName != "" ) {
                        param = parser.readAttribute( paramName,
                                                      fcn->getParamDefault( i ) );
                        if ( param == "" )
                            break;
                        modelArgList.push_back( param );
                        ++i;
                        paramName = fcn->getParamName( i );
                    }
                } else {
                    while ( std::getline( paramStream, param, ' ' ) ) {
                        modelArgList.push_back( param );
                    }
                }
                EvtModelAlias newAlias( alias, model, modelArgList );
                modelAliasList.push_back( newAlias );

            } else if ( parser.getTagTitle() == "chargeConj" ) {
                std::string particle = parser.readAttribute( "particle" );
                std::string conjugate = parser.readAttribute( "conjugate" );

                EvtId a = EvtPDL::getId( particle );
                EvtId abar = EvtPDL::getId( conjugate );

                checkParticle( particle );
                checkParticle( conjugate );

                EvtPDL::aliasChgConj( a, abar );

            } else if ( parser.getTagTitle() == "conjDecay" ) {
                std::string particle = parser.readAttribute( "particle" );

                EvtId a = EvtPDL::getId( particle );
                EvtId abar = EvtPDL::chargeConj( a );

                checkParticle( particle );
                checkParticle( abar.getName() );

                if ( m_decayTables[tableIndex][a.getAlias()].getNMode() != 0 ) {
                    if ( verbose )
                        EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                            << "Redefined decay of " << particle.c_str()
                            << " in ConjDecay" << endl;

                    m_decayTables[tableIndex][a.getAlias()].removeDecay();
                }

                //take contents of abar and conjugate and store in a
                m_decayTables[tableIndex][a.getAlias()].makeChargeConj(
                    &m_decayTables[tableIndex][abar.getAlias()] );

            } else if ( parser.getTagTitle() == "define" ) {
                std::string name = parser.readAttribute( "name" );
                std::string value = parser.readAttribute( "value" );
                EvtSymTable::define( name, value );

            } else if ( parser.getTagTitle() == "particle" ) {
                std::string name = parser.readAttribute( "name" );
                double mass = parser.readAttributeDouble( "mass" );
                double width = parser.readAttributeDouble( "width" );
                double minMass = parser.readAttributeDouble( "massMin" );
                double maxMass = parser.readAttributeDouble( "massMax" );
                std::string birthFactor = parser.readAttribute(
                    "includeBirthFactor" );
                std::string decayFactor = parser.readAttribute(
                    "includeDecayFactor" );
                std::string lineShape = parser.readAttribute( "lineShape" );
                double blattWeisskopfD = parser.readAttributeDouble(
                    "blattWeisskopfFactor" );
                double blattWeisskopfB = parser.readAttributeDouble(
                    "blattWeisskopfBirth" );

                EvtId thisPart = EvtPDL::getId( name );
                checkParticle( name );

                if ( mass != -1 ) {
                    EvtPDL::reSetMass( thisPart, mass );
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Refined mass for "
                        << EvtPDL::name( thisPart ).c_str() << " to be " << mass
                        << endl;
                }
                if ( width != -1 ) {
                    EvtPDL::reSetWidth( thisPart, width );
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Refined width for "
                        << EvtPDL::name( thisPart ).c_str() << " to be "
                        << width << endl;
                }
                if ( minMass != -1 ) {
                    EvtPDL::reSetMassMin( thisPart, minMass );
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Refined minimum mass for "
                        << EvtPDL::name( thisPart ).c_str() << " to be "
                        << minMass << endl;
                }
                if ( maxMass != -1 ) {
                    EvtPDL::reSetMassMax( thisPart, maxMass );
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Refined maximum mass for "
                        << EvtPDL::name( thisPart ).c_str() << " to be "
                        << maxMass << endl;
                }
                if ( !birthFactor.empty() ) {
                    EvtPDL::includeBirthFactor( thisPart,
                                                stringToBoolean( birthFactor ) );
                    if ( verbose ) {
                        if ( stringToBoolean( birthFactor ) ) {
                            EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                                << "Include birth factor for "
                                << EvtPDL::name( thisPart ).c_str() << endl;
                        } else {
                            EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                                << "No longer include birth factor for "
                                << EvtPDL::name( thisPart ).c_str() << endl;
                        }
                    }
                }
                if ( !decayFactor.empty() ) {
                    EvtPDL::includeDecayFactor( thisPart,
                                                stringToBoolean( decayFactor ) );
                    if ( verbose ) {
                        if ( stringToBoolean( decayFactor ) ) {
                            EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                                << "Include decay factor for "
                                << EvtPDL::name( thisPart ).c_str() << endl;
                        } else {
                            EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                                << "No longer include decay factor for "
                                << EvtPDL::name( thisPart ).c_str() << endl;
                        }
                    }
                }
                if ( !lineShape.empty() ) {
                    EvtPDL::changeLS( thisPart, lineShape );
                    if ( verbose )
                        EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                            << "Change lineshape to " << lineShape << " for "
                            << EvtPDL::name( thisPart ).c_str() << endl;
                }
                if ( blattWeisskopfD != -1 ) {
                    EvtPDL::reSetBlatt( thisPart, blattWeisskopfD );
                    if ( verbose )
                        EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                            << "Redefined Blatt-Weisskopf factor "
                            << EvtPDL::name( thisPart ).c_str() << " to be "
                            << blattWeisskopfD << endl;
                }
                if ( blattWeisskopfB != -1 ) {
                    EvtPDL::reSetBlattBirth( thisPart, blattWeisskopfB );
                    if ( verbose )
                        EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                            << "Redefined Blatt-Weisskopf birth factor "
                            << EvtPDL::name( thisPart ).c_str() << " to be "
                            << blattWeisskopfB << endl;
                }
            } else if ( parser.getTagTitle() == "lineShapePW" ) {
                std::string parent = parser.readAttribute( "parent" );
                std::string daug1 = parser.readAttribute( "daug1" );
                std::string daug2 = parser.readAttribute( "daug2" );
                int pw = parser.readAttributeInt( "pw" );

                checkParticle( parent );
                checkParticle( daug1 );
                checkParticle( daug2 );

                EvtId thisPart = EvtPDL::getId( parent );
                EvtId thisD1 = EvtPDL::getId( daug1 );
                EvtId thisD2 = EvtPDL::getId( daug2 );

                EvtPDL::setPWForDecay( thisPart, pw, thisD1, thisD2 );
                EvtPDL::setPWForBirthL( thisD1, pw, thisPart, thisD2 );
                EvtPDL::setPWForBirthL( thisD2, pw, thisPart, thisD1 );
                if ( verbose )
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Redefined Partial wave for " << parent.c_str()
                        << " to " << daug1.c_str() << " " << daug2.c_str()
                        << " (" << pw << ")" << endl;

            } else if ( parser.getTagTitle() == "decay" ) {    //start of a particle
                brfrSum = 0.;
                decayParent = parser.readAttribute( "name" );
                checkParticle( decayParent );
                ipar = EvtPDL::getId( decayParent );

                if ( m_decayTables[tableIndex][ipar.getAlias()].getNMode() != 0 ) {
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Redefined decay of " << decayParent.c_str() << endl;
                    m_decayTables[tableIndex][ipar.getAlias()].removeDecay();
                }

            } else if ( parser.getTagTitle() == "copyDecay" ) {
                std::string particle = parser.readAttribute( "particle" );
                std::string copy = parser.readAttribute( "copy" );

                EvtId newipar = EvtPDL::getId( particle );
                EvtId oldipar = EvtPDL::getId( copy );

                checkParticle( particle );
                checkParticle( copy );

                if ( m_decayTables[tableIndex][newipar.getAlias()].getNMode() !=
                     0 ) {
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Redefining decay of " << particle << endl;
                    m_decayTables[tableIndex][newipar.getAlias()].removeDecay();
                }
                m_decayTables[tableIndex][newipar.getAlias()] =
                    m_decayTables[tableIndex][oldipar.getAlias()];

            } else if ( parser.getTagTitle() == "removeDecay" ) {
                decayParent = parser.readAttribute( "particle" );
                checkParticle( decayParent );
                ipar = EvtPDL::getId( decayParent );

                if ( m_decayTables[tableIndex][ipar.getAlias()].getNMode() == 0 ) {
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "No decays to delete for " << decayParent.c_str()
                        << endl;
                } else {
                    EvtGenReport( EVTGEN_DEBUG, "EvtGen" )
                        << "Deleting selected decays of " << decayParent.c_str()
                        << endl;
                }

            } else if ( parser.getTagTitle() == "pythiaParam" ) {
                Command command;
                command["GENERATOR"] = parser.readAttribute( "generator" );
                command["MODULE"] = parser.readAttribute( "module" );
                command["PARAM"] = parser.readAttribute( "param" );
                command["VALUE"] = parser.readAttribute( "value" );
                command["VERSION"] = "PYTHIA8";
                extGenCommands->addCommand( "PYTHIA", command );

            } else if ( parser.getTagTitle() == "pythia6Param" ) {
                Command command;
                command["GENERATOR"] = parser.readAttribute( "generator" );
                command["MODULE"] = parser.readAttribute( "module" );
                command["PARAM"] = parser.readAttribute( "param" );
                command["VALUE"] = parser.readAttribute( "value" );
                command["VERSION"] = "PYTHIA6";
                extGenCommands->addCommand( "PYTHIA", command );

            } else if ( parser.getTagTitle() == "/data" ) {    //end of data
                endReached = true;
                parser.close();
                break;
            } else if ( parser.getTagTitle() == "Title" ||
                        parser.getTagTitle() == "Details" ||
                        parser.getTagTitle() == "Author" ||
                        parser.getTagTitle() == "Version"
                        //the above tags are expected to be in the XML decay file but are not used by EvtGen
                        || parser.getTagTitle() == "dalitzDecay" ||
                        parser.getTagTitle() == "copyDalitz" ) {
                //the above tags are only used by EvtGenModels/EvtDalitzTable
            } else {
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "Unknown tag " << parser.getTagTitle()
                    << " found in XML decay file near line "
                    << parser.getLineNumber() << ". Tag will be ignored."
                    << endl;
            }
            //TAGS FOUND UNDER DECAY
        } else if ( parser.getParentTagTitle() == "decay" ) {
            if ( parser.getTagTitle() == "channel" ) {    //start of a channel
                std::size_t nDaughters = 0;
                EvtId daughter[MAX_DAUG];

                EvtDecayBase* temp_fcn_new;
                std::string temp_fcn_new_model;
                std::vector<std::string> temp_fcn_new_args;

                double brfr = parser.readAttributeDouble( "br" );
                std::string daugStr = parser.readAttribute( "daughters" );
                std::istringstream daugStream( daugStr );
                std::string model = parser.readAttribute( "model" );
                std::string paramStr = parser.readAttribute( "params" );
                std::istringstream paramStream( paramStr );
                bool decVerbose = parser.readAttributeBool( "verbose" );

                bool decFSR = parser.readAttributeBool( "fsr" );

                if ( parser.readAttribute( "photos" ) != "" ) {
                    EvtGenReport( EVTGEN_WARNING, "EvtGen" )
                        << "'photos' is deprecated. Use 'fsr' instead. " << endl;

                    decFSR = parser.readAttributeBool( "photos" );
                }

                bool decSummary = parser.readAttributeBool( "summary" );

                std::string daugh;
                while ( std::getline( daugStream, daugh, ' ' ) ) {
                    checkParticle( daugh );
                    daughter[nDaughters++] = EvtPDL::getId( daugh );
                }

                int modelAlias = -1;
                for ( size_t iAlias = 0; iAlias < modelAliasList.size();
                      iAlias++ ) {
                    if ( modelAliasList[iAlias].matchAlias( model ) ) {
                        modelAlias = iAlias;
                        break;
                    }
                }

                if ( modelAlias == -1 ) {
                    if ( !modelist.isModel( model ) ) {
                        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                            << "Expected to find a model name near line "
                            << parser.getLineNumber() << ","
                            << "found:" << model.c_str() << endl;
                        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                            << "Will terminate execution!" << endl;
                        ::abort();
                    }
                } else {
                    model = modelAliasList[modelAlias].getName();
                }

                temp_fcn_new_model = model;
                temp_fcn_new = modelist.getFcn( model );

                if ( decFSR )
                    temp_fcn_new->setFSR();
                if ( decVerbose )
                    temp_fcn_new->setVerbose();
                if ( decSummary )
                    temp_fcn_new->setSummary();

                int ierr;
                if ( modelAlias == -1 ) {
                    std::string param;
                    if ( paramStr == "" ) {
                        int i( 0 );
                        std::string paramName = temp_fcn_new->getParamName( 0 );
                        while ( paramName != "" ) {
                            param = parser.readAttribute(
                                paramName, temp_fcn_new->getParamDefault( i ) );
                            if ( param == "" )
                                break;    //params must be added in order so we can't just skip the missing ones
                            temp_fcn_new_args.push_back(
                                EvtSymTable::get( param, ierr ) );
                            if ( ierr ) {
                                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                    << "Reading arguments near line "
                                    << parser.getLineNumber()
                                    << " and found:" << param.c_str() << endl;
                                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                    << "Will terminate execution!" << endl;
                                ::abort();
                            }
                            ++i;
                            paramName = temp_fcn_new->getParamName( i );
                        }

                    } else {    //if the params are not set seperately
                        while ( std::getline( paramStream, param, ' ' ) ) {
                            temp_fcn_new_args.push_back(
                                EvtSymTable::get( param, ierr ) );
                            if ( ierr ) {
                                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                    << "Reading arguments near line "
                                    << parser.getLineNumber()
                                    << " and found:" << param.c_str() << endl;
                                EvtGenReport( EVTGEN_ERROR, "EvtGen" )
                                    << "Will terminate execution!" << endl;
                                ::abort();
                            }
                        }
                    }
                } else {
                    std::vector<std::string> copyMe =
                        modelAliasList[modelAlias].getArgList();
                    temp_fcn_new_args = copyMe;
                }

                brfrSum += brfr;

                temp_fcn_new->saveDecayInfo( ipar, nDaughters, daughter,
                                             temp_fcn_new_args.size(),
                                             temp_fcn_new_args,
                                             temp_fcn_new_model, brfr );

                double massMin = 0.0;

                for ( int i = 0; i < temp_fcn_new->nRealDaughters(); i++ ) {
                    if ( EvtPDL::getMinMass( daughter[i] ) > 0.0001 ) {
                        massMin += EvtPDL::getMinMass( daughter[i] );
                    } else {
                        massMin += EvtPDL::getMeanMass( daughter[i] );
                    }
                }

                // Get the specific decay list for this parent
                EvtParticleDecayList& decayList =
                    m_decayTables[tableIndex][ipar.getAlias()];

                decayList.addMode( temp_fcn_new, brfrSum, massMin );

                std::vector<EvtId> daughterList;
                for ( std::size_t k = 0; k < nDaughters; k++ ) {
                    daughterList.push_back( daughter[k] );
                }

                const std::string hash =
                    EvtDecayHash::createHash( ipar, daughterList, temp_fcn_new );

                // Use the new delegation method
                decayList.storeDecayIndices( hash, tableIndex,
                                             decayList.getNMode() - 1 );

            } else if ( parser.getTagTitle() == "/decay" ) {    //end of a particle
                m_decayTables[tableIndex][ipar.getAlias()].finalize();
            } else
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "Unexpected tag " << parser.getTagTitle()
                    << " found in XML decay file near line "
                    << parser.getLineNumber() << ". Tag will be ignored."
                    << endl;
            //TAGS FOUND UNDER REMOVEDECAY
        } else if ( parser.getParentTagTitle() == "removeDecay" ) {
            if ( parser.getTagTitle() == "channel" ) {    //start of a channel
                int nDaughters = 0;
                EvtId daughter[MAX_DAUG];

                std::string daugStr = parser.readAttribute( "daughters" );
                std::istringstream daugStream( daugStr );

                std::string daugh;
                while ( std::getline( daugStream, daugh, ' ' ) ) {
                    checkParticle( daugh );
                    daughter[nDaughters++] = EvtPDL::getId( daugh );
                }

                EvtDecayBase* temp_fcn_new = modelist.getFcn( "PHSP" );
                std::vector<std::string> temp_fcn_new_args;
                std::string temp_fcn_new_model( "PHSP" );
                temp_fcn_new->saveDecayInfo( ipar, nDaughters, daughter, 0,
                                             temp_fcn_new_args,
                                             temp_fcn_new_model, 0. );
                m_decayTables[tableIndex][ipar.getAlias()].removeMode(
                    temp_fcn_new );
            } else if ( parser.getTagTitle() != "/removeDecay" ) {
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "Unexpected tag " << parser.getTagTitle()
                    << " found in XML decay file near line "
                    << parser.getLineNumber() << ". Tag will be ignored."
                    << endl;
            }
        }
    }    //while lines in file

    if ( !endReached ) {
        EvtGenReport( EVTGEN_INFO, "EvtGen" )
            << "Either the decay file ended prematurely or the file is badly formed.\n"
            << "Error occured near line" << parser.getLineNumber() << endl;
        ::abort();
    }

    //Now we may need to reset the minimum mass for some particles????
    for ( size_t ii = 0; ii < EvtPDL::entries(); ii++ ) {
        EvtId temp( ii, ii );
        const std::size_t nModTot = getNMode( ii, tableIndex );
        //no decay modes
        if ( nModTot == 0 ) {
            continue;
        }
        //0 width?
        if ( EvtPDL::getWidth( temp ) < 0.0000001 ) {
            continue;
        }

        double minMass = EvtPDL::getMaxMass( temp );
        for ( std::size_t jj = 0; jj < nModTot; jj++ ) {
            const double tmass =
                m_decayTables[tableIndex][ii].getDecay( jj ).getMassMin();
            if ( tmass < minMass )
                minMass = tmass;
        }
        if ( minMass > EvtPDL::getMinMass( temp ) ) {
            if ( verbose )
                EvtGenReport( EVTGEN_INFO, "EvtGen" )
                    << "Given allowed decays, resetting minMass "
                    << EvtPDL::name( temp ).c_str() << " "
                    << EvtPDL::getMinMass( temp ) << " to " << minMass << endl;
            EvtPDL::reSetMassMin( temp, minMass );
        }
    }
}

bool EvtDecayTable::stringToBoolean( const std::string& valStr ) const
{
    return ( valStr == "true" || valStr == "1" || valStr == "on" ||
             valStr == "yes" );
}

void EvtDecayTable::checkParticle( const std::string& particle ) const
{
    if ( EvtPDL::getId( particle ) == EvtId( -1, -1 ) ) {
        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
            << "Unknown particle name:" << particle.c_str() << endl;
        EvtGenReport( EVTGEN_ERROR, "EvtGen" )
            << "Will terminate execution!" << endl;
        ::abort();
    }
}

EvtDecayBase* EvtDecayTable::findDecayModel( const EvtId id,
                                             const std::size_t modeInt,
                                             const std::size_t tableIndex )
{
    return this->findDecayModel( id.getAlias(), modeInt, tableIndex );
}

EvtDecayBase* EvtDecayTable::findDecayModel( const std::size_t aliasInt,
                                             const std::size_t modeInt,
                                             const std::size_t tableIndex )
{
    assert( tableIndex < getNDecayTables() );
    assert( aliasInt < EvtPDL::entries() );
    assert( modeInt < m_decayTables[tableIndex][aliasInt].getNMode() );

    // Return the model pointer
    return ( aliasInt < EvtPDL::entries() )
             ? m_decayTables[tableIndex][aliasInt].getDecayModel( modeInt )
             : nullptr;
}

bool EvtDecayTable::hasPythia( const EvtId id, const std::size_t tableIndex ) const
{
    return this->hasPythia( id.getAlias(), tableIndex );
}

bool EvtDecayTable::hasPythia( const std::size_t aliasInt,
                               const std::size_t tableIndex ) const
{
    assert( tableIndex < getNDecayTables() );

    return ( aliasInt < EvtPDL::entries() )
             ? m_decayTables[tableIndex][aliasInt].isJetSet()
             : false;
}

std::size_t EvtDecayTable::getNModes( const EvtId id,
                                      const std::size_t tableIndex ) const
{
    assert( tableIndex < getNDecayTables() );

    return this->getNModes( id.getAlias(), tableIndex );
}

std::size_t EvtDecayTable::getNModes( const std::size_t aliasInt,
                                      const std::size_t tableIndex ) const
{
    assert( tableIndex < getNDecayTables() );

    return ( aliasInt < EvtPDL::entries() )
             ? m_decayTables[tableIndex][aliasInt].getNMode()
             : 0;
}

int EvtDecayTable::findChannel( const EvtId parent, const std::string& model,
                                const std::size_t ndaug, const EvtId* daugs,
                                const std::size_t narg, const std::string* args,
                                const std::size_t tableIndex ) const
{
    const auto& parentDecayList = m_decayTables[tableIndex].at(
        parent.getAlias() );
    EvtId daugs_scratch[50];

    for ( std::size_t i = 0; i < parentDecayList.getNMode(); i++ ) {
        const EvtDecayBase* decayModel =
            parentDecayList.getDecay( i ).getDecayModel();

        bool right = true;

        right = right && model == decayModel->getModelName();
        right = right &&
                ( ndaug == static_cast<std::size_t>( decayModel->getNDaug() ) );
        right = right &&
                ( narg == static_cast<std::size_t>( decayModel->getNArg() ) );

        if ( right ) {
            for ( std::size_t j = 0; j < ndaug; j++ ) {
                daugs_scratch[j] = daugs[j];
            }

            std::size_t nmatch = 0;

            for ( std::size_t j = 0;
                  j < static_cast<std::size_t>( decayModel->getNDaug() ); j++ ) {
                for ( std::size_t k = 0; k < ndaug; k++ ) {
                    if ( daugs_scratch[k] == decayModel->getDaug( j ) ) {
                        daugs_scratch[k] = EvtId( -1, -1 );
                        nmatch++;
                        break;
                    }
                }
            }

            right = right && ( nmatch == ndaug );

            for ( std::size_t j = 0;
                  j < static_cast<std::size_t>( decayModel->getNArg() ); j++ ) {
                right = right && ( args[j] == decayModel->getArgStr( j ) );
            }
        }
        if ( right )
            return i;
    }
    return -1;
}

int EvtDecayTable::inChannelList( const EvtId parent, const std::size_t ndaug,
                                  const EvtId* daugs,
                                  const std::size_t tableIndex ) const
{
    EvtId daugs_scratch[MAX_DAUG];

    int dsum = 0;
    for ( std::size_t i = 0; i < ndaug; i++ ) {
        dsum += daugs[i].getAlias();
    }

    std::size_t nmatch;

    const std::size_t ipar = parent.getAlias();

    const std::size_t nmode = m_decayTables[tableIndex][ipar].getNMode();

    for ( std::size_t i = 0; i < nmode; i++ ) {
        EvtDecayBase* thedecaymodel =
            m_decayTables[tableIndex][ipar].getDecay( i ).getDecayModel();

        if ( thedecaymodel->getDSum() == dsum ) {
            const std::size_t nd = thedecaymodel->getNDaug();

            if ( ndaug == nd ) {
                for ( std::size_t j = 0; j < ndaug; j++ ) {
                    daugs_scratch[j] = daugs[j];
                }
                nmatch = 0;
                for ( std::size_t j = 0; j < nd; j++ ) {
                    for ( std::size_t k = 0; k < ndaug; k++ ) {
                        if ( EvtId( daugs_scratch[k] ) ==
                             thedecaymodel->getDaug( j ) ) {
                            daugs_scratch[k] = EvtId( -1, -1 );
                            nmatch++;
                            break;
                        }
                    }
                }
                if ( ( nmatch == ndaug ) &&
                     ( !( ( thedecaymodel->getModelName() == "JETSET" ) ||
                          ( thedecaymodel->getModelName() == "PYTHIA" ) ) ) ) {
                    return i;
                }
            }
        }
    }

    return -1;
}

std::vector<std::string> EvtDecayTable::splitString(
    const std::string& theString, const std::string& splitter ) const
{
    // Code from STLplus
    std::vector<std::string> result;

    if ( !theString.empty() && !splitter.empty() ) {
        for ( std::string::size_type offset = 0;; ) {
            std::string::size_type found = theString.find( splitter, offset );

            if ( found != std::string::npos ) {
                std::string tmpString = theString.substr( offset, found - offset );
                if ( tmpString.size() > 0 ) {
                    result.push_back( tmpString );
                }
                offset = found + splitter.size();
            } else {
                std::string tmpString =
                    theString.substr( offset, theString.size() - offset );
                if ( tmpString.size() > 0 ) {
                    result.push_back( tmpString );
                }
                break;
            }
        }
    }

    return result;
}
