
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

#ifndef TEST_CONFIG_HH
#define TEST_CONFIG_HH

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"

#include "nlohmann/json.hpp"

#include <cmath>
#include <string>
#include <utility>
#include <vector>

/**
 * @enum FSRGenerator
 * @brief Supported Final-State Radiation (FSR) engines.
 */
enum class FSRGenerator
{
    PHOTOS,            ///< PHOTOS generator
    SherpaPhotons1,    ///< Sherpa Photons generator, mode 1
    SherpaPhotons20,    ///< Sherpa Photons generator, mode 2, exact ME calculations off
    SherpaPhotons21,    ///< Sherpa Photons generator, mode 2, exact ME calculations on
    VinciaQED           ///< Vincia QED shower generator
};

/**
 * @enum ThreadModel
 * @brief Enumeration of possible models for multi-threading
*/
enum class ThreadModel
{
    StdLib,    ///< C++ standard library model
    TBB        ///< Intel Thread Building Blocks model
};

//! \cond DOXYGEN_IGNORE

/*
   Here we define a custom version of the NLOHMANN_JSON_SERIALIZE_ENUM macro.
   The macro supplied by the nlohmann_json package will convert any
   unrecognised string to the first enum state, which here we throw an
   exception in such cases.
   In addition, we define the to_string utility function.
*/

#define CUSTOM_NLOHMANN_JSON_SERIALIZE_ENUM( ENUM_TYPE, ... )                     \
    template <typename BasicJsonType>                                             \
    inline void to_json( BasicJsonType& j, const ENUM_TYPE& e )                   \
    {                                                                             \
        static_assert( std::is_enum<ENUM_TYPE>::value,                            \
                       #ENUM_TYPE " must be an enum!" );                          \
        static const std::pair<ENUM_TYPE, BasicJsonType> m[] = __VA_ARGS__;       \
        auto it = std::find_if(                                                   \
            std::begin( m ), std::end( m ),                                       \
            [e]( const std::pair<ENUM_TYPE, BasicJsonType>& ej_pair ) -> bool     \
            { return ej_pair.first == e; } );                                     \
        if ( it == std::end( m ) ) {                                              \
            throw std::runtime_error{                                             \
                "ERROR in conversion to JSON, invalid state for " #ENUM_TYPE };   \
        }                                                                         \
        j = it->second;                                                           \
    }                                                                             \
    template <typename BasicJsonType>                                             \
    inline void from_json( const BasicJsonType& j, ENUM_TYPE& e )                 \
    {                                                                             \
        static_assert( std::is_enum<ENUM_TYPE>::value,                            \
                       #ENUM_TYPE " must be an enum!" );                          \
        static const std::pair<ENUM_TYPE, BasicJsonType> m[] = __VA_ARGS__;       \
        auto it = std::find_if(                                                   \
            std::begin( m ), std::end( m ),                                       \
            [&j]( const std::pair<ENUM_TYPE, BasicJsonType>& ej_pair ) -> bool    \
            { return ej_pair.second == j; } );                                    \
        if ( it == std::end( m ) ) {                                              \
            throw std::runtime_error{                                             \
                "ERROR in conversion from JSON, invalid state for " #ENUM_TYPE }; \
        }                                                                         \
        e = it->first;                                                            \
    }                                                                             \
    inline std::string to_string( const ENUM_TYPE& e )                            \
    {                                                                             \
        static_assert( std::is_enum<ENUM_TYPE>::value,                            \
                       #ENUM_TYPE " must be an enum!" );                          \
        nlohmann::json j;                                                         \
        to_json( j, e );                                                          \
        return j.get<std::string>();                                              \
    }

// Generate functions for serialisation of the FSRGenerator and ThreadModel enums

CUSTOM_NLOHMANN_JSON_SERIALIZE_ENUM(
    FSRGenerator, {
                      {         FSRGenerator::PHOTOS,          "PHOTOS"},
                      { FSRGenerator::SherpaPhotons1,  "SherpaPhotons1"},
                      {FSRGenerator::SherpaPhotons20, "SherpaPhotons20"},
                      {FSRGenerator::SherpaPhotons21, "SherpaPhotons21"},
                      {      FSRGenerator::VinciaQED,       "VinciaQED"},
} )

CUSTOM_NLOHMANN_JSON_SERIALIZE_ENUM( ThreadModel,
                                     {
                                         {ThreadModel::StdLib, "StdLib"},
                                         {   ThreadModel::TBB,    "TBB"},
} )

//! \endcond

/**
 * @class HistInfo
 * @brief Metadata for a histogram mapping JSON variables to EvtParticle indices.
 * * Stores which daughter indices ($d_1, d_2$) should be used to calculate the 
 * physics variable for the X and (optionally) Y axes.
 */
class HistInfo {
  public:
    /**
     * @enum Axis
     * @brief Enumeration of histogram axes
    */
    enum class Axis
    {
        X,
        Y
    };

    /// @brief 1D histogram constructor
    HistInfo( const std::string& name, const int d1, const int d2 ) :
        m_nameX{ name }, m_d1X{ d1 }, m_d2X{ d2 }
    {
    }

    /// @brief 2D histogram constructor
    HistInfo( const std::string& nameX, const int d1X, const int d2X,
              const std::string& nameY, const int d1Y, const int d2Y ) :
        m_nameX{ nameX },
        m_nameY{ nameY },
        m_d1X{ d1X },
        m_d2X{ d2X },
        m_d1Y{ d1Y },
        m_d2Y{ d2Y }
    {
    }

    /// @return Reference to variable name (prevents string copies) for given axis
    const std::string& getName( const Axis var = Axis::X ) const
    {
        return ( var == Axis::Y ) ? m_nameY : m_nameX;
    }

    /// Retrieve daughter 1 index for given axis
    int getd1( const Axis var = Axis::X ) const
    {
        return ( var == Axis::Y ) ? m_d1Y : m_d1X;
    }

    /// Retrieve daughter 2 index for given axis
    int getd2( const Axis var = Axis::X ) const
    {
        return ( var == Axis::Y ) ? m_d2Y : m_d2X;
    }

  private:
    /// x-axis variable name
    std::string m_nameX;
    /// y-axis variable name
    std::string m_nameY;
    /// x-axis daughter 1 index
    int m_d1X{ 0 };
    /// x-axis daughter 2 index
    int m_d2X{ 0 };
    /// y-axis daughter 1 index
    int m_d1Y{ 0 };
    /// y-axis daughter 2 index
    int m_d2Y{ 0 };
};

/**
 * @class TestHistos
 * @brief Container for thread-local histogram sets to be populated for a given test.
 * * To support multi-threading (TBB/StdLib), each thread generates its own TestHistos.
 * These are merged by the main thread using the @ref add method (Reduce pattern), 
 * after synchronisation, and saved to the output file.
 *
 * To work properly with tbb::parallel_reduce, a default-constructed TestHistos
 * instance must act like a zero in a summation operation.
*/
class TestHistos {
  public:
    /// Default constructor
    TestHistos() = default;
    /// Constructor - creates the histograms specified in the JSON configuration
    TestHistos( const std::string& parentName, const nlohmann::json& config );
    /// Copy constructor
    TestHistos( const TestHistos& rhs );
    /// Move constructor
    TestHistos( TestHistos&& rhs ) noexcept;
    /// Copy asignment operator
    TestHistos& operator=( const TestHistos& rhs );
    /// Move asignment operator
    TestHistos& operator=( TestHistos&& rhs ) noexcept;
    /// Destructor
    ~TestHistos() = default;

    /**
     * @brief Merges histograms from another thread into this instance.
     * @param rhs The histogram set to merge.
     */
    void add( const TestHistos& rhs );

    /** @brief Scales histograms by 1/Integral. */
    void normalise();

    /** @brief Writes all histograms to the output ROOT file. */
    void save( TFile* outputFile );

    /// typedef for 1D histogram store
    using HistStore1D = std::vector<std::pair<HistInfo, std::unique_ptr<TH1>>>;
    /// typedef for 2D histogram store
    using HistStore2D = std::vector<std::pair<HistInfo, std::unique_ptr<TH2>>>;

    /// Retrieve a const reference to the 1D histogram store
    const HistStore1D& get1DHistos() const { return m_1DhistVect; }
    /// Retrieve a reference to the 1D histogram store
    HistStore1D& get1DHistos() { return m_1DhistVect; }
    /// Retrieve a const reference to the 2D histogram store
    const HistStore2D& get2DHistos() const { return m_2DhistVect; }
    /// Retrieve a reference to the 2D histogram store
    HistStore2D& get2DHistos() { return m_2DhistVect; }
    /// Retrieve a const pointer to the mixed histogram
    const TH1* getMixedHist() const { return m_mixedHist.get(); }
    /// Retrieve a pointer to the mixed histogram
    TH1* getMixedHist() { return m_mixedHist.get(); }

    /**
     * @brief Compares the current set of histograms against a reference ROOT file.
     * * Iterates through all 1D, 2D, and mixed histograms stored in this instance, 
     * attempts to find histograms with matching names in the specified reference 
     * file, and performs a Chi-Squared compatibility test.
     * * @note Uses the ROOT Chi2TestX method with the "WW" option, assuming 
     * normalized or weighted distributions.
     * * @param refFileName Path to the .root file containing reference distributions.
     */
    void compareWithReference( const std::string& refFileName ) const;

  private:
    /// Swap the histogram stores between two instances
    void swap( TestHistos& rhs ) noexcept;

    /// The store of 1D histograms
    HistStore1D m_1DhistVect;
    /// The store of 2D histograms
    HistStore2D m_2DhistVect;
    /// The mixed histogram
    std::unique_ptr<TH1> m_mixedHist;
};

/**
 * @struct TestConfig
 * @brief Container for all parameters required to initialise and run TestDecayModel.
 * These are read from JSON files.
 */
struct TestConfig {
    /** @name Decay topology */
    ///@{
    /// PDG ID of the parent particle
    std::string parentName;
    /// PGD IDs of all first-generation decay products
    std::vector<std::string> daughterNames;
    /// PDG IDs of all second-generation decay products
    std::vector<std::vector<std::string>> grandDaughterNames;

    /// EvtGen decay model name
    std::vector<std::string> modelNames;
    /// Model-specific parameters
    // @note: Parameters are read as strings to support flexible EvtGen model parsing
    std::vector<std::vector<std::string>> modelParameters;

    /// Enable/disable generation of charge-conjugate mode per decay node.
    std::vector<bool> doConjDecay;

    /// Extra EvtGen instructions: global commands, e.g. noFSR.
    std::vector<std::string> extraCommands;
    ///@}

    /** @name Decay tables, Particle properties & Weighting */
    ///@{

    /**
     * @brief Paths to the decay tables (.dec).
     * @details The first entry is the 'nominal' table used for event generation.
     * Subsequent entries are 'alternative' tables used for calculating reweighting factors.
     */
    std::vector<std::string> decayTables;

    /**
     * @param tableIndex 0-based internal index of the decay table used for histogramming.
     * @note This is parsed from a 1-based index in the JSON configuration.
     */
    std::size_t tableIndex;

    /**
     * @brief Identifies the filter applied when calculating decay chain weights.
     * @see TestDecayModel::initialiseFilter for supported strings (e.g., "all", "containsBHadron").
     */
    std::string filterFunctionName;

    /// Path to the Particle Data List (.pdl) file defining particle properties.
    std::string evtPDL;
    ///@}

    /** @name FSR & Fiducial cuts */
    ///@{
    FSRGenerator fsrGenerator;    ///< The FSR generator to use

    /**
     * @brief Cutoff requirements FSR studies
     */
    ///@{
    /// Required number of FSR photons for fiducial selection (0 = default = no limit).
    std::size_t nFSRphotons;

    /// Minimum energy threshold for FSR photons ($E_{\gamma} > E_{min}$).
    // Default $E_{min} = 0.1$ keV
    double FSRminEnergy;

    /// Minimum separation from the reference axis ($\Delta R_{\gamma} > \Delta R_{min}$).
    // Default $\Delta R_{min} = 0$
    double FSRminDeltaR;
    ///@}

    ///@}

    /** @name Execution & Performance */
    ///@{
    std::size_t nEvents;     ///< Total number of events to generate.
    std::size_t nThreads;    ///< Number of threads for parallel execution.
    ThreadModel threadModel;    ///< Threading model: selection between Serial, StdLib, or TBB.
    std::size_t rngSeed;    ///< Base for the random number generator seed.

    /// Flag to control printing of debug output
    bool debugFlag;
    ///@}

    /** @name Output data storage */
    ///@{
    /// The container of validation histograms to be filled
    TestHistos testHistograms;
    ///@}

    /** @name Metadata and Output */
    ///@{
    /// File name name for the output ROOT file
    std::string outFileName;
    /// File name for the reference ROOT file
    std::string refFileName;
    /// File name for the generated decay file
    std::string decFileName;
    ///@}
};

#endif
