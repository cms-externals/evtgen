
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

#include "testDecayModel.hh"

#include "EvtGen/EvtGen.hh"

#include "EvtGenBase/EvtAbsRadCorr.hh"
#include "EvtGenBase/EvtConst.hh"
#include "EvtGenBase/EvtDecayBase.hh"
#include "EvtGenBase/EvtDecayTable.hh"
#include "EvtGenBase/EvtId.hh"
#include "EvtGenBase/EvtKine.hh"
#include "EvtGenBase/EvtMTRandomEngine.hh"
#include "EvtGenBase/EvtPDL.hh"
#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtParticleDecayList.hh"
#include "EvtGenBase/EvtParticleFactory.hh"
#include "EvtGenBase/EvtRandom.hh"
#include "EvtGenBase/EvtVector4R.hh"

#ifdef EVTGEN_EXTERNAL
#include "EvtGenExternal/EvtExternalGenList.hh"
#include "EvtGenExternal/EvtSherpaPhotons.hh"
#endif

#include "TROOT.h"

#include "tbb/blocked_range.h"
#include "tbb/global_control.h"
#include "tbb/parallel_reduce.h"

#include <chrono>
#include <fstream>
#include <future>
#include <iostream>
#include <list>
#include <memory>

using nlohmann::json;

using namespace EvtGenTest;

std::once_flag TestDecayModel::m_createDecFile_threadlock;

TestDecayModel::TestDecayModel( const json& config ) :
    m_config{
        checkMandatoryFields( config )
            ? readConfig( config )
            : throw std::runtime_error{ "ERROR : json does not contain all required fields" } },
    m_filterFunction{ initialiseFilter() },
    m_factory{ m_config, m_filterFunction }
{
}

bool TestDecayModel::checkMandatoryFields( const json& config )
{
    const std::array<std::string, 7> mandatoryFields{ "parent",    "daughters",
                                                      "models",    "parameters",
                                                      "outfile",   "events",
                                                      "histograms" };
    const std::array<std::string, 7> mandatoryHistoFields{
        "title", "variable", "d1", "d2", "nbins", "xmin", "xmax" };
    const std::array<std::string, 6> extra2DHistoFields{ "variableY", "d1Y",
                                                         "d2Y",       "nbinsY",
                                                         "ymin",      "ymax" };

    bool allMandatoryFields{ true };

    for ( const auto& field : mandatoryFields ) {
        if ( !config.contains( field ) ) {
            std::cerr << "ERROR : json does not contain required field: " << field
                      << std::endl;
            allMandatoryFields = false;
            continue;
        }
        if ( field == "histograms" ) {
            const json& jHistos{ config.at( "histograms" ) };
            for ( const auto& hInfo : jHistos ) {
                for ( const auto& hField : mandatoryHistoFields ) {
                    if ( !hInfo.contains( hField ) ) {
                        std::cerr
                            << "ERROR : json does not contain required field for histogram definition: "
                            << hField << std::endl;
                        allMandatoryFields = false;
                    }
                }
                if ( hInfo.contains( extra2DHistoFields[0] ) ) {
                    for ( const auto& hField : extra2DHistoFields ) {
                        if ( !hInfo.contains( hField ) ) {
                            std::cerr
                                << "ERROR : json does not contain required field for 2D histogram definition: "
                                << hField << std::endl;
                            allMandatoryFields = false;
                        }
                    }
                }
            }
        }
    }

    return allMandatoryFields;
}

TestConfig TestDecayModel::readConfig( const json& config )
{
    TestConfig cfg;

    // =========================================================================
    // Decay topology (mandatory and optional)
    // =========================================================================

    // Get mandatory decay topology configs first
    cfg.parentName = config.at( "parent" ).get<std::string>();
    cfg.daughterNames = config.at( "daughters" ).get<std::vector<std::string>>();
    cfg.modelNames = config.at( "models" ).get<std::vector<std::string>>();
    cfg.modelParameters =
        config.at( "parameters" ).get<std::vector<std::vector<std::string>>>();

    // Check for optional fields
    if ( config.contains( "grand_daughters" ) &&
         config.at( "grand_daughters" ).is_array() ) {
        cfg.grandDaughterNames = config.at( "grand_daughters" )
                                     .get<std::vector<std::vector<std::string>>>();
    }

    if ( config.contains( "do_conjugate_decay" ) &&
         config.at( "do_conjugate_decay" ).is_array() ) {
        cfg.doConjDecay =
            config.at( "do_conjugate_decay" ).get<std::vector<bool>>();
    }
    if ( cfg.doConjDecay.size() != cfg.modelNames.size() ) {
        cfg.doConjDecay.resize( cfg.modelNames.size(), false );
    }

    if ( config.contains( "extras" ) && config.at( "extras" ).is_array() ) {
        cfg.extraCommands = config.at( "extras" ).get<std::vector<std::string>>();
    }

    // =========================================================================
    // Decay tables, Particle properties & Weighting (optional)
    // =========================================================================

    // Decay tables: default to DECAY.DEC if none provided
    cfg.decayTables = config.value( "decay_tables",
                                    std::vector<std::string>{ "../DECAY.DEC" } );

    // Table Index: default is 1.
    const std::size_t userIdx = config.value( "table_index", 1 );
    if ( userIdx < 1 || userIdx > cfg.decayTables.size() ) {
        throw std::runtime_error( "table_index (" + std::to_string( userIdx ) +
                                  ") is out of range. Valid range is [1, " +
                                  std::to_string( cfg.decayTables.size() ) + "]" );
    }

    // Convert 1-based (user) to 0-based (internal)
    cfg.tableIndex = userIdx - 1;

    // Filter Function: default is "all"
    cfg.filterFunctionName = config.value( "filter_function", "all" );

    // PDL Path: default is "../evt.pdl"
    cfg.evtPDL = config.value( "evt_pdl", "../evt.pdl" );

    // =========================================================================
    // FSR & Fiducial cuts (optional)
    // =========================================================================

    // Set the FSR generator. Use PHOTOS by default.
    cfg.fsrGenerator = FSRGenerator::PHOTOS;
    if ( config.contains( "fsr_generator" ) ) {
        cfg.fsrGenerator = config.at( "fsr_generator" ).get<FSRGenerator>();
    }

    // Request a fix number of FSR photons to fill histograms
    // Zero means no requirement (default)
    cfg.nFSRphotons = 0;
    if ( config.contains( "fsr_photons" ) ) {
        cfg.nFSRphotons = config.at( "fsr_photons" ).get<std::size_t>();
    }

    // Request a minimum photon energy to fill histograms
    // The default corresponds to the default cutoff value at 1e-7 GeV
    cfg.FSRminEnergy = 1e-7;
    if ( config.contains( "fsr_min_energy" ) ) {
        cfg.FSRminEnergy = config.at( "fsr_min_energy" ).get<double>();
    }

    // Request a minimum cone radius between FSR photon and leading particle to fill histograms,
    // Zero means no requirement (default)
    cfg.FSRminDeltaR = 0;
    if ( config.contains( "fsr_min_dR" ) ) {
        cfg.FSRminDeltaR = config.at( "fsr_min_dR" ).get<double>();
    }

    // =========================================================================
    // Execution & Performance (mandatory and optional)
    // =========================================================================

    // Mandatory total number of events to generate
    cfg.nEvents = config.at( "events" ).get<std::size_t>();

    // Optional number of threads to use, 1 by default
    cfg.nThreads = 1;
    if ( config.contains( "threads" ) ) {
        cfg.nThreads = config.at( "threads" ).get<std::size_t>();
    }

    // Optional type of threading to use, stdlib by default
    cfg.threadModel = ThreadModel::StdLib;
    if ( config.contains( "thread_model" ) ) {
        cfg.threadModel = config.at( "thread_model" ).get<ThreadModel>();
    }

    // Optional RNG seed base (defaults to zero), to which the event number is added
    cfg.rngSeed = 0;
    if ( config.contains( "rng_seed" ) ) {
        cfg.rngSeed = config.at( "rng_seed" ).get<std::size_t>();
    }

    cfg.debugFlag = ( config.contains( "debug_flag" ) &&
                      config.at( "debug_flag" ).is_boolean() )
                      ? config.at( "debug_flag" ).get<bool>()
                      : false;

    // =========================================================================
    // Output data storage (mandatory histograms)
    // =========================================================================

    cfg.testHistograms = TestHistos{ cfg.parentName, config.at( "histograms" ) };

    // =========================================================================
    // Metadata and Output (mandatory)
    // =========================================================================

    // Set reference and output file names
    // Insert fsrGenerator name if FSR simulation is not deactivated
    const bool noFSR = std::find( cfg.extraCommands.begin(),
                                  cfg.extraCommands.end(),
                                  "noFSR" ) != cfg.extraCommands.end();

    const std::string fileNameEnd =
        noFSR ? ".root" : "_" + to_string( cfg.fsrGenerator ) + ".root";

    if ( !noFSR ) {
        // Check that the FSR generator is OK given how EvtGen was compiled
#ifndef EVTGEN_PHOTOS
        if ( cfg.fsrGenerator == FSRGenerator::PHOTOS ) {
            throw std::runtime_error{
                "Invalid test configuration using PHOTOS FSR generator since EvtGen was not compiled with PHOTOS support" };
        }
#endif
#ifndef EVTGEN_SHERPA
        if ( cfg.fsrGenerator == FSRGenerator::SherpaPhotons1 ||
             cfg.fsrGenerator == FSRGenerator::SherpaPhotons20 ||
             cfg.fsrGenerator == FSRGenerator::SherpaPhotons21 ) {
            throw std::runtime_error{
                "Invalid test configuration using Sherpa Photons FSR generator since EvtGen was not compiled with Sherpa support" };
        }
#endif
#ifndef EVTGEN_PYTHIA
        if ( cfg.fsrGenerator == FSRGenerator::VinciaQED ) {
            throw std::runtime_error{
                "Invalid test configuration using VinciaQED FSR generator since EvtGen was not compiled with Pythia8 support" };
        }
#endif
    }

    // Output file name is mandatory, ref and dec file names derive from it
    const auto outFileStrSize = config.at( "outfile" ).get<std::string>().size() -
                                5;

    cfg.outFileName =
        config.at( "outfile" ).get<std::string>().substr( 0, outFileStrSize ) +
        fileNameEnd;
    cfg.refFileName = "Ref/" + cfg.outFileName;
    cfg.decFileName = cfg.outFileName.substr( 0, cfg.outFileName.size() - 5 ) +
                      ".dec";

    return cfg;
}

VariableFactory::FilterFunc TestDecayModel::initialiseFilter()
{
    static const std::unordered_map<std::string, VariableFactory::FilterFunc>
        filterRegistry = {
            { "containsBeautyHadron", []( const EvtParticle* particle )
 { return Utils::hasQuark( particle, 5 ); }             },
            {  "containsCharmHadron", []( const EvtParticle* particle )
 { return Utils::hasQuark( particle, 4 ); }             },
            {"containsStrangeHadron", []( const EvtParticle* particle )
 { return Utils::hasQuark( particle, 3 ); }             },
            {                  "all",  []( const EvtParticle* /*particle*/ ) { return true; }}
    };

    auto it = filterRegistry.find( m_config.filterFunctionName );
    if ( it == filterRegistry.end() ) {
        throw std::out_of_range( "Unknown filter function: " +
                                 m_config.filterFunctionName );
    }

    return it->second;
}

void TestDecayModel::run()
{
    // Check that the models are OK given how EvtGen was compiled
#ifndef EVTGEN_TAUOLA
    if ( std::find( m_config.modelNames.begin(), m_config.modelNames.end(),
                    "TAUOLA" ) != m_config.modelNames.end() ) {
        std::cout << "Skipping test for TAUOLA model since EvtGen was not compiled with Tauola support"
                  << std::endl;
        return;
    }
#endif
#ifndef EVTGEN_PYTHIA
    if ( std::find( m_config.modelNames.begin(), m_config.modelNames.end(),
                    "PYTHIA" ) != m_config.modelNames.end() ) {
        std::cout << "Skipping test for PYTHIA model since EvtGen was not compiled with Pythia8 support"
                  << std::endl;
        return;
    }
#endif

    TestHistos theHistos;

    const auto start{ std::chrono::steady_clock::now() };

    if ( m_config.nThreads > 1 ) {
        // Run multi-threaded using the specified thread model
        switch ( m_config.threadModel ) {
            case ThreadModel::StdLib:
                theHistos = runStdThreads();
                break;
            case ThreadModel::TBB:
                theHistos = runTBBThreads();
                break;
        }
    } else {
        // Run in the main thread
        theHistos = runDecayBody( 0, m_config.nEvents );
    }

#ifdef EVTGEN_SHERPA
    // The Sherpa and PHOTONS++ instances are static global instances inside EvtGen
    // as they are not thread safe (they are mutexed). From Sherpa 3.0.0 on,
    // the internal Sherpa settings are also a static global instance.
    // Because of the static destruction order fiasco,
    // we need to control the order in which the static instances are destroyed.
    // This is done by hand inside the function below. If the function below is not called,
    // a SegFault occurs at the end of the program execution when using Sherpa for FSR.
    EvtSherpaPhotons::finalise();
#endif

    const auto end{ std::chrono::steady_clock::now() };
    const std::chrono::duration<double, std::milli> elapsed_ms{ ( end - start ) };
    const std::chrono::duration<double, std::milli> elapsed_ms_per_event{
        elapsed_ms / m_config.nEvents };

    std::cout << "Took " << elapsed_ms.count() << " ms to generate "
              << m_config.nEvents << " events using " << m_config.nThreads
              << " " << to_string( m_config.threadModel ) << " threads ("
              << elapsed_ms_per_event.count() << " ms per event)" << std::endl;

    // Normalise histograms.
    theHistos.normalise();

    // Compare with reference histograms
    theHistos.compareWithReference( m_config.refFileName );

    // Create the root output file and write the histograms to it
    // Only save the mixed/unmixed histogram for neutral K, D, B
    std::unique_ptr<TFile> outFile{
        TFile::Open( m_config.outFileName.c_str(), "recreate" ) };
    theHistos.save( outFile.get() );
    outFile->Close();
    std::cout << "Created output file: " << m_config.outFileName.c_str()
              << std::endl;
}

TestHistos TestDecayModel::runStdThreads() const
{
    // Determine the number of threads and the number of events per thread
    const std::size_t nThreads{ std::min( m_config.nThreads, m_config.nEvents ) };
    const std::size_t nEventsPerThread{ ( m_config.nEvents % nThreads )
                                            ? m_config.nEvents / nThreads + 1
                                            : m_config.nEvents / nThreads };

    // Create the store for the results from each thread
    std::vector<std::future<TestHistos>> allHistos;
    allHistos.reserve( nThreads );

    // Launch the threads
    std::size_t firstEvent{ 0 };
    std::size_t nEvents{ nEventsPerThread };

    for ( std::size_t iThread{ 0 }; iThread < nThreads; ++iThread ) {
        // The last thread may need to generate slightly fewer events to get the required total
        if ( ( firstEvent + nEvents ) >= m_config.nEvents ) {
            nEvents = m_config.nEvents - firstEvent;
        }

        std::cout << "Thread " << iThread << " will generate " << nEvents
                  << " events" << std::endl;

        allHistos.emplace_back(
            std::async( std::launch::async, [this, firstEvent, nEvents]()
                        { return runDecayBody( firstEvent, nEvents ); } ) );

        firstEvent += nEvents;
    }

    // Now wait for each thread to finish
    bool complete{ false };
    do {
        // Set the flag to completed and set it back if we find incomplete threads
        complete = true;
        for ( auto& future : allHistos ) {
            auto status = future.wait_for( std::chrono::seconds( 10 ) );
            if ( status != std::future_status::ready ) {
                complete = false;
            }
        }
    } while ( !complete );

    // Accumulate the histograms from all threads
    TestHistos theHistos{ allHistos[0].get() };
    for ( std::size_t iThread{ 1 }; iThread < nThreads; ++iThread ) {
        theHistos.add( allHistos[iThread].get() );
    }

    return theHistos;
}

TestHistos TestDecayModel::runTBBThreads() const
{
    tbb::global_control gc{ tbb::global_control::parameter::max_allowed_parallelism,
                            m_config.nThreads };

    TestHistos null_hist;

    return tbb::parallel_reduce(
        tbb::blocked_range<std::size_t>( 0, m_config.nEvents ), null_hist,
        [this]( const tbb::blocked_range<std::size_t>& range,
                const TestHistos& init ) -> TestHistos
        {
            std::cout << "Thread "
                      << tbb::this_task_arena::current_thread_index()
                      << " will generate " << range.size()
                      << " events: " << range.begin() << " - " << range.end()
                      << std::endl;
            TestHistos tmp{ init };
            tmp.add( runDecayBody( range.begin(), range.size() ) );
            return tmp;
        },
        []( const TestHistos& lhs, const TestHistos& rhs ) -> TestHistos
        {
            TestHistos tmp{ lhs };
            tmp.add( rhs );
            return tmp;
        } );
}

TestHistos TestDecayModel::runDecayBody( const std::size_t firstEvent,
                                         const std::size_t nEvents ) const
{
    // Initialise the EvtGen object and hence the EvtPDL tables
    // The EvtGen object is used by generateEvents, while the
    // latter are also used within createDecFile

    // Define the random number generator
    static thread_local auto randomEngine{ std::make_unique<EvtMTRandomEngine>() };

    // TODO - need to streamline the extra models stuff
    static thread_local EvtAbsRadCorr* radCorrEngine{ nullptr };
    std::list<EvtDecayBase*> extraModels;

    static thread_local bool initialised{ false };

#ifdef EVTGEN_EXTERNAL
    if ( !initialised ) {
        bool convertPythiaCodes( false );
        bool useEvtGenRandom( true );
        bool seedTauolaFortran( true );
        EvtExternalGenList genList( convertPythiaCodes, "", "gamma",
                                    useEvtGenRandom, seedTauolaFortran );
        switch ( m_config.fsrGenerator ) {
            case FSRGenerator::PHOTOS:
                radCorrEngine = genList.getPhotosModel();
                break;
            case FSRGenerator::SherpaPhotons1:
                radCorrEngine = genList.getSherpaPhotonsModel( 1e-7, 1, 0 );
                break;
            case FSRGenerator::SherpaPhotons20:
                radCorrEngine = genList.getSherpaPhotonsModel( 1e-7, 2, 0 );
                break;
            case FSRGenerator::SherpaPhotons21:
                radCorrEngine = genList.getSherpaPhotonsModel( 1e-7, 2, 1 );
                break;
            case FSRGenerator::VinciaQED:
                radCorrEngine = genList.getVinciaQEDModel( 1.0e-7 );
        }
        extraModels = genList.getListOfModels();
    }
#endif

    static thread_local EvtGen theGen{ m_config.decayTables, m_config.evtPDL,
                                       randomEngine.get(), radCorrEngine,
                                       &extraModels };

    // Creates a decay file based on json file input
    // We don't want this to be called by every thread!
    std::call_once( m_createDecFile_threadlock, [this]() { createDecFile(); } );

    // Read the decay file
    if ( !initialised ) {
        theGen.readUDecay( m_config.decFileName.c_str() );
        initialised = true;
    }

    // Define the histograms to be saved
    TestHistos theHistos{ m_config.testHistograms };

    // Generate events and fill histograms
    generateEvents( theGen, theHistos, firstEvent, nEvents );

    return theHistos;
}

void TestDecayModel::createDecFile() const
{
    std::ofstream decFile{ m_config.decFileName };

    // --- Alias & ChargeConj Definitions ---
    // Aliases are needed if the daughters have their own decay ("grand_daughters" exist)
    std::vector<std::string> aliasPrefix( m_config.daughterNames.size(), "" );

    for ( std::size_t i = 0; i < m_config.daughterNames.size(); ++i ) {
        if ( m_config.grandDaughterNames.empty() ||
             m_config.grandDaughterNames[i].empty() ) {
            continue;
        }

        const std::string& dName = m_config.daughterNames[i];
        aliasPrefix[i] = "My";

        decFile << "Alias My" << dName << " " << dName << "\n";

        if ( m_config.doConjDecay[i + 1] ) {
            // Handle name collisions if the conjugate is also a primary daughter
            std::string conjAlias =
                EvtPDL::chargeConj( EvtPDL::getId( dName ) ).getName();
            const bool collision = std::find( m_config.daughterNames.begin(),
                                              m_config.daughterNames.end(),
                                              conjAlias ) !=
                                   m_config.daughterNames.end();

            if ( collision ) {
                conjAlias += "_" + std::to_string( i );
            }

            decFile << "Alias My" << conjAlias << " "
                    << EvtPDL::chargeConj( EvtPDL::getId( dName ) ).getName()
                    << "\n";
            decFile << "ChargeConj My" << dName << " My" << conjAlias << "\n";
        } else if ( m_config.doConjDecay[0] ) {
            decFile << "ChargeConj My" << dName << " My" << dName << "\n";
        }
    }

    // --- Extra Commands ---
    for ( const auto& cmd : m_config.extraCommands ) {
        decFile << cmd << "\n";
    }

    // --- Parent Decay Block ---
    decFile << "#\nDecay " << m_config.parentName << "\n1.0";
    for ( std::size_t i = 0; i < m_config.daughterNames.size(); ++i ) {
        decFile << " " << aliasPrefix[i] << m_config.daughterNames[i];
    }
    decFile << " " << m_config.modelNames[0];
    for ( const auto& p : m_config.modelParameters[0] ) {
        decFile << " " << p;
    }
    decFile << ";\nEnddecay\n";

    if ( m_config.doConjDecay[0] ) {
        std::string pConj =
            EvtPDL::chargeConj( EvtPDL::getId( m_config.parentName ) ).getName();
        decFile << "CDecay " << pConj << "\n";
    }

    // --- Daughter -> Granddaughter Decays ---
    for ( std::size_t i = 0; i < m_config.grandDaughterNames.size(); ++i ) {
        if ( m_config.grandDaughterNames[i].empty() ) {
            continue;
        }

        decFile << "#\nDecay " << aliasPrefix[i] << m_config.daughterNames[i]
                << "\n1.0";
        for ( const auto& gdName : m_config.grandDaughterNames[i] ) {
            decFile << " " << gdName;
        }

        decFile << " " << m_config.modelNames[i + 1];
        for ( const auto& p : m_config.modelParameters[i + 1] ) {
            decFile << " " << p;
        }
        decFile << ";\nEnddecay\n";

        if ( m_config.doConjDecay[i + 1] ) {
            // Reuse the same naming logic as the Alias section
            std::string conjAlias =
                EvtPDL::chargeConj( EvtPDL::getId( m_config.daughterNames[i] ) )
                    .getName();
            if ( std::count( m_config.daughterNames.begin(),
                             m_config.daughterNames.end(), conjAlias ) ) {
                conjAlias += "_" + std::to_string( i );
            }
            decFile << "CDecay " << aliasPrefix[i] << conjAlias << "\n";
        }
    }

    decFile << "#\nEnd\n";
    decFile.close();
}

void TestDecayModel::generateEvents( EvtGen& theGen, TestHistos& theHistos,
                                     const std::size_t firstEvent,
                                     const std::size_t nEvents ) const
{
    // Generate the decays
    const EvtId parId = EvtPDL::getId( m_config.parentName.c_str() );
    const EvtId conjId = m_config.doConjDecay[0] ? EvtPDL::chargeConj( parId )
                                                 : parId;

    for ( std::size_t i = firstEvent; i < ( firstEvent + nEvents ); ++i ) {
        if ( i % 1000 == 0 ) {
            std::cout << "Event " << firstEvent + nEvents - i << std::endl;
        }

        // seed the RNG based on the event number
        EvtRandom::setSeed( m_config.rngSeed + i );

        // Generate Particle and Decay
        EvtParticle* parent = createParentParticle( parId, conjId );
        theGen.generateDecay( parent );

        // Handle Mixing and Get the actual Decaying Particle
        EvtParticle* decaying = handleMixing( parent, theHistos );

        if ( m_config.debugFlag ) {
            printDebugTree( parent );
        }

        // Early exit if FSR cuts are not met
        if ( !isFiducialEvent( decaying ) ) {
            parent->deleteTree();
            continue;
        }

        // Fill Histograms
        fill1DHistograms( decaying, theHistos );
        fill2DHistograms( decaying, theHistos );

        if ( m_config.debugFlag && parent ) {
            parent->printTree();
        }

        if ( parent ) {
            parent->deleteTree();
        }
    }
}

EvtParticle* TestDecayModel::createParentParticle( const EvtId parId,
                                                   const EvtId conjId ) const
{
    // Initial 4-momentum and particle
    EvtVector4R pInit( EvtPDL::getMass( parId ), 0.0, 0.0, 0.0 );
    if ( EvtRandom::Flat() < 0.5 ) {
        return EvtParticleFactory::particleFactory( parId, pInit );
    } else {
        return EvtParticleFactory::particleFactory( conjId, pInit );
    }
}

EvtParticle* TestDecayModel::handleMixing( EvtParticle* parent,
                                           TestHistos& theHistos ) const

{
    TH1* mixedHist = theHistos.getMixedHist();
    if ( !mixedHist ) {
        return parent;
    }

    if ( parent->getNDaug() == 1 ) {
        mixedHist->Fill( 1 );
        return parent->getDaug( 0 );    // The "Actual" parent after mixing
    }
    mixedHist->Fill( 0 );
    return parent;
}

bool TestDecayModel::isFiducialEvent( EvtParticle* parent ) const
{
    // Only apply these checks if "yesFSR" is in the output filename
    if ( m_config.outFileName.find( "yesFSR" ) == std::string::npos ) {
        return true;
    }

    // Check if the event is in the fiducial FSR region
    // (This usually checks if photons are within certain acceptance cuts)
    if ( !Utils::inFiducialFSRregion( parent, m_config.FSRminEnergy,
                                      m_config.FSRminDeltaR ) ) {
        return false;
    }

    // If a specific number of FSR photons is required, verify the count
    if ( m_config.nFSRphotons > 0 ) {
        const std::size_t actualFSRCount = Utils::countFSRphotons(
            parent, m_config.FSRminEnergy, m_config.FSRminDeltaR );

        if ( actualFSRCount != m_config.nFSRphotons ) {
            return false;
        }
    }

    return true;
}

void TestDecayModel::fill1DHistograms( EvtParticle* parent,
                                       TestHistos& theHistos ) const
{
    // Find the reference axis (Leading charged child)
    const int leadingIdx = ( m_config.outFileName.find( "yesFSR" ) ==
                             std::string::npos )
                             ? -1
                             : Utils::findChargedChildWithMaxE( parent );

    for ( auto& [info, hist] : theHistos.get1DHistos() ) {
        if ( !hist ) {
            continue;
        }

        const std::string& name = info.getName();

        // Case of per-daughter logic
        if ( name.find( "_perDaughter" ) != std::string::npos ) {
            fillPerDaughter( parent, info, hist.get() );
        }
        // FSR Specific Logic
        else if ( name.find( "_FSRPhotons" ) != std::string::npos ) {
            fillFSRPhotons( parent, info, hist.get(), leadingIdx );
        }
        // Standard event-level logic
        else {
            const double val = m_factory.getValue( parent, name, info.getd1(),
                                                   info.getd2() );

            // Obtain decay weight which is calculated recursively by looping
            // over the whole decay chain. The table index determines the table that
            // will be used to obtain the numerator of the weight.
            // The filter function selects the particles
            // for which the weights will be considered in the calculation.
            const double eventWeight =
                ( m_config.tableIndex == 0 )
                    ? 1.0
                    : parent->getDecayChainWeight( m_config.tableIndex,
                                                   m_filterFunction );
            hist->Fill( val, eventWeight );
        }
    }
}

void TestDecayModel::fill2DHistograms( EvtParticle* parent,
                                       TestHistos& theHistos ) const
{
    for ( auto& [info, hist] : theHistos.get2DHistos() ) {
        if ( !hist ) {
            continue;
        }
        const double valueX{ m_factory.getValue(
            parent, info.getName( HistInfo::Axis::X ),
            info.getd1( HistInfo::Axis::X ), info.getd2( HistInfo::Axis::X ) ) };
        const double valueY{ m_factory.getValue(
            parent, info.getName( HistInfo::Axis::Y ),
            info.getd1( HistInfo::Axis::Y ), info.getd2( HistInfo::Axis::Y ) ) };
        hist->Fill( valueX, valueY );
    }
}

void TestDecayModel::fillPerDaughter( EvtParticle* parent, const HistInfo& info,
                                      TH1* hist ) const
{
    std::string varName = info.getName();
    const std::string perDaughter = "_perDaughter";

    // Strip the suffix to get the base variable name
    size_t pos = varName.find( perDaughter );
    varName.erase( pos, perDaughter.length() );

    // Identify if a specific particle type is requested (e.g., _isCharged)
    const std::string isStr = "_is";
    size_t isPos = varName.find( isStr );
    std::string requestedType = "";
    if ( isPos != std::string::npos ) {
        requestedType = varName.substr( isPos + 3 );
        varName.erase( isPos );
    }

    // Loop over all children
    for ( int iChild = 0; iChild < static_cast<int>( parent->getNDaug() );
          ++iChild ) {
        EvtParticle* child = parent->getDaug( iChild );
        const auto partGroup = Utils::getPartGroup( child->getPDGId() );

        // Filter by particle type if requested
        if ( requestedType.empty() ||
             Utils::isPartType( partGroup, requestedType ) ) {
            // We use iChild + 1 because we use 1-based indexing
            const double val = m_factory.getValue( parent, varName, iChild + 1,
                                                   0 );

            // Since this loop goes over the first generation,
            // we use the decay weight associated with the daughter
            // (instead of looping recursively)
            const double weight = ( m_config.tableIndex == 0 )
                                    ? 1.0
                                    : child->getDecayWeight( m_config.tableIndex );
            hist->Fill( val, weight );
        }
    }
}

void TestDecayModel::fillFSRPhotons( EvtParticle* parent, const HistInfo& info,
                                     TH1* hist, const int leadingIdx ) const
{
    if ( leadingIdx == -1 ) {
        return;    // No axis to calculate DeltaR against
    }

    std::string varName = info.getName();
    const std::string fsrStr = "_FSRPhotons";
    const std::string ewStr = "_EnergyWeight";

    // Check for Energy Weighting modifier
    bool useEnergyWeight = false;
    const size_t ewPos = varName.find( ewStr );
    if ( ewPos != std::string::npos ) {
        useEnergyWeight = true;
        varName.erase( ewPos, ewStr.length() );
    }

    // Strip FSR suffix
    const size_t fsrPos = varName.find( fsrStr );
    varName.erase( fsrPos, fsrStr.length() );

    const EvtVector4R decayAxis =
        parent->getDaug( leadingIdx )->getP4LabBeforeFSR();

    // Iterate and fill for photons passing cuts
    for ( int i = 0; i < static_cast<int>( parent->getNDaug() ); ++i ) {
        EvtParticle* child = parent->getDaug( i );

        // Only look at photons marked as FSR
        if ( child->getAttribute( "FSR" ) == 1 ) {
            const double energy = child->getP4().get( 0 );
            const double dR = Utils::photonDeltaREtaPhi( child->getP4Lab(),
                                                         decayAxis );

            if ( energy > m_config.FSRminEnergy && dR > m_config.FSRminDeltaR ) {
                // Calculation: d1 is the photon, d2 is the reference charged track
                const double val = m_factory.getValue( parent, varName, i + 1,
                                                       leadingIdx + 1 );

                const double weight = useEnergyWeight ? energy : 1.0;
                hist->Fill( val, weight );
            }
        }
    }
}

void TestDecayModel::printDebugTree( EvtParticle* parent ) const
{
    if ( !parent ) {
        return;
    }

    std::cout << "Parent PDG code: " << parent->getPDGId() << " has daughters "
              << parent->getNDaug() << std::endl;

    for ( std::size_t iDaughter = 0; iDaughter < parent->getNDaug();
          ++iDaughter ) {
        const EvtParticle* d = parent->getDaug( iDaughter );
        std::cout << "  Daughter " << iDaughter << " PDG: " << d->getPDGId()
                  << " has daughters " << d->getNDaug() << std::endl;

        for ( std::size_t iGrand = 0; iGrand < d->getNDaug(); ++iGrand ) {
            const EvtParticle* gd = d->getDaug( iGrand );
            std::cout << "    Granddaughter " << iGrand
                      << " PDG: " << gd->getPDGId() << " has daughters "
                      << gd->getNDaug() << std::endl;
        }
    }
}

int main( int argc, char* argv[] )
{
    if ( argc < 2 || argc > 3 ) {
        std::cerr << "Expecting at least one argument: test configuration json file"
                  << "\nAdditional argument supported for: general configuration json file"
                  << std::endl;
        return 1;
    }

    // Tweak ROOT behaviour
    ROOT::EnableThreadSafety();
    TH1::AddDirectory( kFALSE );

    // Load input file in json format
    const std::string testConfigFileName{ argv[1] };
    const std::string generalConfigFileName{
        ( argc > 2 ) ? argv[2] : "jsonFiles/config/default.json" };

    json generalConfig;
    json testConfig;

    {
        std::ifstream inputStr{ generalConfigFileName };
        inputStr >> generalConfig;
    }

    {
        std::ifstream inputStr{ testConfigFileName };
        inputStr >> testConfig;
    }

    if ( testConfig.is_array() ) {
        for ( auto& cc : testConfig ) {
            cc.merge_patch( generalConfig );
            TestDecayModel test{ cc };
            test.run();
        }
    } else {
        testConfig.merge_patch( generalConfig );
        TestDecayModel test{ testConfig };
        test.run();
    }

    return 0;
}
