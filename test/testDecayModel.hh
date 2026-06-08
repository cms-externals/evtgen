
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

#ifndef TEST_DECAY_MODEL_HH
#define TEST_DECAY_MODEL_HH

#include "testConfig.hh"
#include "variableFactory.hh"
#include "variableUtils.hh"

#include <mutex>

class EvtGen;
class EvtParticle;

/**
 * @class TestDecayModel
 * @brief Orchestrates the validation of a specific EvtGen decay chain.
 *
 * The test configuration is loaded from a JSON object.
 * This contains the configuration of the model to test and the histograms to
 * fill, plus the configuration of how to run the test (FSR settings, thread
 * model, number of threads).
 *
 * This class handles the lifecycle of a decay test:
 * **Configuration**: Parses JSON files for model parameters and histogram definitions.
 * **Environment**: Generates the temporary `.dec` file and initializes the RNG.
 * **Execution**: Supports Serial, StdThreads, or TBB execution models.
 * **Validation**: Computes physics variables via @ref VariableFactory and fills histograms.
 */
class TestDecayModel {
  public:
    /**
     * @brief Constructs the model from a JSON configuration.
     * @param config The JSON object containing "parentName", "daughterNames", "histograms", etc.
     * @throws std::runtime_error if mandatory fields are missing.
     */
    explicit TestDecayModel( const nlohmann::json& config );

    /**
     * @brief Executes the full test suite as configured.
     * * Orchestrates the threading model and merges results into the final output.
     */
    void run();

  private:
    /** @name Configuration Helpers */
    ///@{
    /// Check that all mandatory fields are present in the JSON record
    static bool checkMandatoryFields( const nlohmann::json& config );

    /// Populate the test configuration from the JSON record
    static TestConfig readConfig( const nlohmann::json& config );

    /// Initialise filter function for calculation of chain decay weights
    VariableFactory::FilterFunc initialiseFilter();
    ///@}

    /** @name Threading & Execution Models */
    ///@{
    /// Run multi-threaded with standard library threading model
    TestHistos runStdThreads() const;

    /// Run multi-threaded with Intel Thread Building Blocks threading model
    TestHistos runTBBThreads() const;

    /**
     * @brief The core event loop for a specific thread/process.
     * For the specified range of events, run the main body: initialise,
     * create and read the decay file, generate events
     *
     * @param firstEvent The starting event index (used for RNG seeding).
     * @param nEvents The number of events to process in this block.
     * @return A TestHistos object containing results from this range.
     */
    TestHistos runDecayBody( const std::size_t firstEvent,
                             const std::size_t nEvents ) const;

    ///@}

    /** @name Physics Simulation Generation */
    ///@{

    /// Creates the decay file (`.dec`) for the decay chain under test.
    /// Uses a @ref std::once_flag for thread-safety.
    void createDecFile() const;

    /// Main event loop: generates the specified range of events and triggers histogram filling.
    void generateEvents( EvtGen& theGen, TestHistos& theHistos,
                         const std::size_t firstEvent,
                         const std::size_t nEvents ) const;

    /// Instantiates the parent particle, randomly choosing between ID and Anti-ID if requested.
    EvtParticle* createParentParticle( const EvtId parId,
                                       const EvtId conjId ) const;

    /// Detects and fills mixing state, returning the pointer to the decaying particle.
    EvtParticle* handleMixing( EvtParticle* parent, TestHistos& theHistos ) const;

    /// Applies FSR requirements (photon counts and kinematics) if "yesFSR" is active.
    bool isFiducialEvent( EvtParticle* parent ) const;
    ///@}

    /** @name Histogram Filling Logic */
    ///@{

    /// Iterates through 1D histogram definitions and dispatches to specialized histogram fillers.
    void fill1DHistograms( EvtParticle* parent, TestHistos& theHistos ) const;

    /// Fills 2D correlation histograms.
    void fill2DHistograms( EvtParticle* parent, TestHistos& theHistos ) const;

    /**
     * @brief Fills a histogram for every daughter matching a specific PDG type.
     * Used when the variable name contains "_perDaughter".
     */
    void fillPerDaughter( EvtParticle* parent, const HistInfo& info,
                          TH1* hist ) const;

    /**
     * @brief Fills histograms for each FSR photon passing fiducial cuts.
     * @param leadingIdx Index of the charged track used as the reference axis for angular separation.
     */
    void fillFSRPhotons( EvtParticle* parent, const HistInfo& info, TH1* hist,
                         const int leadingIdx ) const;
    ///@}

    /// Logs the decay tree structure to stdout if debugFlag is enabled.
    void printDebugTree( EvtParticle* parent ) const;

    // Members

    /** @name Configuration & Logic Engines */
    ///@{
    /// The test configuration loaded from JSON.
    const TestConfig m_config;

    /// Filter for calculation of decay chain weight
    const VariableFactory::FilterFunc m_filterFunction;

    /// The instance of the variable factory used to calculate physics observables.
    const VariableFactory m_factory;
    ///@}

    /** @name Synchronisation */
    ///@{
    /// Thread safety mutex to ensure the .dec file is only written once in parallel runs.
    static std::once_flag m_createDecFile_threadlock;
    ///@}
};

#endif
