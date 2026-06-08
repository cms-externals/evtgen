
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

#include "testConfig.hh"

#include <iomanip>
#include <iostream>

using nlohmann::json;

TestHistos::TestHistos( const std::string& parentName, const json& config )
{
    // Histogram information
    const std::size_t nHistos{ config.size() };

    m_1DhistVect.reserve( nHistos );
    m_2DhistVect.reserve( nHistos );

    for ( const auto& hInfo : config ) {
        const auto varTitle{ hInfo.at( "title" ).get<std::string>() };

        const auto varName{ hInfo.at( "variable" ).get<std::string>() };
        // Integer values that define what particles need to be used
        // for invariant mass combinations or helicity angles etc
        const auto d1{ hInfo.at( "d1" ).get<int>() };
        const auto d2{ hInfo.at( "d2" ).get<int>() };

        const auto nBins{ hInfo.at( "nbins" ).get<int>() };
        const auto xmin{ hInfo.at( "xmin" ).get<double>() };
        const auto xmax{ hInfo.at( "xmax" ).get<double>() };

        std::string histName( varName );
        if ( d1 != 0 ) {
            histName += "_";
            histName += std::to_string( d1 );
        }
        if ( d2 != 0 ) {
            histName += "_";
            histName += std::to_string( d2 );
        }

        if ( !hInfo.contains( "variableY" ) ) {
            auto hist = std::make_unique<TH1D>( histName.c_str(),
                                                varTitle.c_str(), nBins, xmin,
                                                xmax );
            m_1DhistVect.emplace_back(
                std::make_pair( HistInfo{ varName, d1, d2 }, std::move( hist ) ) );
        } else {
            const auto varNameY{ hInfo.at( "variableY" ).get<std::string>() };
            const auto d1Y{ hInfo.at( "d1Y" ).get<int>() };
            const auto d2Y{ hInfo.at( "d2Y" ).get<int>() };

            const auto nBinsY{ hInfo.at( "nbinsY" ).get<int>() };
            const auto ymin{ hInfo.at( "ymin" ).get<double>() };
            const auto ymax{ hInfo.at( "ymax" ).get<double>() };

            histName += "_";
            histName += varNameY;
            if ( d1Y != 0 ) {
                histName += "_";
                histName += std::to_string( d1Y );
            }
            if ( d2Y != 0 ) {
                histName += "_";
                histName += std::to_string( d2Y );
            }
            auto hist = std::make_unique<TH2D>( histName.c_str(),
                                                varTitle.c_str(), nBins, xmin,
                                                xmax, nBinsY, ymin, ymax );
            m_2DhistVect.emplace_back(
                std::make_pair( HistInfo{ varName, d1, d2, varNameY, d1Y, d2Y },
                                std::move( hist ) ) );
        }
    }

    // Add a mixed/unmixed histogram
    // Useful for the case where the parent is a neutral K, D or B
    const std::array<std::string, 14> parentsThatMix{
        "B_s0", "anti-B_s0", "B_s0L",   "B_s0H", "B0",      "anti-B0", "B0L",
        "B0H",  "D0",        "anti-D0", "K0",    "anti-K0", "K_S0",    "K_L0" };
    if ( std::find( parentsThatMix.begin(), parentsThatMix.end(), parentName ) !=
         parentsThatMix.end() ) {
        const std::string varTitle{ parentName + " mixed" };
        m_mixedHist = std::make_unique<TH1D>( "mixed", varTitle.c_str(), 2, 0.0,
                                              2.0 );
        // TODO maybe set bin labels?
    }
}

TestHistos::TestHistos( const TestHistos& rhs )
{
    m_1DhistVect.reserve( rhs.m_1DhistVect.size() );
    for ( auto& [info, hist] : rhs.m_1DhistVect ) {
        auto newHist = std::unique_ptr<TH1>{ static_cast<TH1*>( hist->Clone() ) };
        m_1DhistVect.push_back( std::make_pair( info, std::move( newHist ) ) );
    }

    m_2DhistVect.reserve( rhs.m_2DhistVect.size() );
    for ( auto& [info, hist] : rhs.m_2DhistVect ) {
        auto newHist = std::unique_ptr<TH2>{ static_cast<TH2*>( hist->Clone() ) };
        m_2DhistVect.push_back( std::make_pair( info, std::move( newHist ) ) );
    }

    if ( rhs.m_mixedHist ) {
        m_mixedHist.reset( static_cast<TH1*>( rhs.m_mixedHist->Clone() ) );
    }
}

TestHistos::TestHistos( TestHistos&& rhs ) noexcept
{
    this->swap( rhs );
}

TestHistos& TestHistos::operator=( const TestHistos& rhs )
{
    TestHistos tmp{ rhs };
    this->swap( tmp );
    return *this;
}

TestHistos& TestHistos::operator=( TestHistos&& rhs ) noexcept
{
    this->swap( rhs );
    return *this;
}

void TestHistos::swap( TestHistos& rhs ) noexcept
{
    m_1DhistVect.swap( rhs.m_1DhistVect );
    m_2DhistVect.swap( rhs.m_2DhistVect );
    std::swap( m_mixedHist, rhs.m_mixedHist );
}

void TestHistos::add( const TestHistos& rhs )
{
    // handle the special case where we have been default constructed and the rhs has not
    if ( m_1DhistVect.empty() && m_2DhistVect.empty() && !m_mixedHist ) {
        ( *this ) = rhs;
        return;
    }

    // TODO - should really check that the sets of histograms are the same between left and right

    const std::size_t n1DHists{ rhs.m_1DhistVect.size() };
    for ( std::size_t i{ 0 }; i < n1DHists; ++i ) {
        m_1DhistVect[i].second->Add( rhs.m_1DhistVect[i].second.get() );
    }

    const std::size_t n2DHists{ rhs.m_2DhistVect.size() };
    for ( std::size_t i{ 0 }; i < n2DHists; ++i ) {
        m_2DhistVect[i].second->Add( rhs.m_2DhistVect[i].second.get() );
    }

    if ( m_mixedHist && rhs.m_mixedHist ) {
        m_mixedHist->Add( rhs.m_mixedHist.get() );
    }
}

void TestHistos::normalise()
{
    for ( auto& [_, hist] : m_1DhistVect ) {
        const double area{ hist->Integral() };
        if ( area > 0.0 ) {
            hist->Scale( 1.0 / area );
        }
    }
    for ( auto& [_, hist] : m_2DhistVect ) {
        const double area{ hist->Integral() };
        if ( area > 0.0 ) {
            hist->Scale( 1.0 / area );
        }
    }
    if ( m_mixedHist ) {
        const double area{ m_mixedHist->Integral() };
        if ( area > 0.0 ) {
            m_mixedHist->Scale( 1.0 / area );
        }
    }
}

void TestHistos::save( TFile* outputFile )
{
    if ( !outputFile )
        return;

    outputFile->cd();

    for ( auto& [info, hist] : m_1DhistVect ) {
        hist->SetDirectory( outputFile );
        hist->Write();
        hist.release();
    }

    for ( auto& [info, hist] : m_2DhistVect ) {
        hist->SetDirectory( outputFile );
        hist->Write();
        hist.release();
    }

    if ( m_mixedHist ) {
        m_mixedHist->SetDirectory( outputFile );
        m_mixedHist->Write();
        m_mixedHist.release();
    }
}

void TestHistos::compareWithReference( const std::string& refFileName ) const
{
    if ( refFileName.empty() ) {
        return;
    }

    std::unique_ptr<TFile> refFile{ TFile::Open( refFileName.c_str(), "READ" ) };
    if ( !refFile || refFile->IsZombie() ) {
        std::cerr << "Error: Could not open reference file " << refFileName
                  << std::endl;
        return;
    }

    const int nameWidth = 40;
    const int valWidth = 10;

    // Lambda to handle the comparison logic for any ROOT histogram type
    auto compare = [&]( const auto& hist, const std::string& name )
    {
        using HistType = typename std::remove_pointer_t<decltype( hist.get() )>;
        const HistType* refHist = dynamic_cast<const HistType*>(
            refFile->Get( name.c_str() ) );

        if ( refHist ) {
            double chiSq{ 0.0 };
            int nDof{ 0 }, iGood{ 0 };
            // "WW" assumes both histograms are weighted (normalised)
            double pValue = refHist->Chi2TestX( hist.get(), chiSq, nDof, iGood,
                                                "WW" );
            std::cout << "[Validation] " << std::left << std::setw( nameWidth )
                      << name << " | " << std::right
                      << "chiSq/nDof: " << std::setw( valWidth - 2 )
                      << std::fixed << std::setprecision( 2 ) << chiSq << " / "
                      << std::left << std::setw( 2 ) << nDof << " | "
                      << "pValue: " << std::setw( valWidth - 2 )
                      << std::scientific << std::setprecision( 4 ) << pValue
                      << " | "
                      << "Int: " << std::setw( valWidth ) << std::fixed
                      << std::setprecision( 1 ) << hist->Integral() << std::endl;

        } else {
            std::cerr << "Warning: Reference histogram not found: " << name
                      << std::endl;
        }
    };

    // Output table header
    std::cout << std::string( 114, '-' ) << std::endl;
    std::cout << std::left << std::setw( nameWidth + 13 ) << "Histogram Name"
              << " | " << std::setw( valWidth + 15 ) << "chiSq/nDof"
              << " | " << std::setw( valWidth + 8 ) << "p-Value"
              << " | "
              << "Integral" << std::endl;
    std::cout << std::string( 114, '-' ) << std::endl;

    // Run comparison for all stores
    for ( const auto& [info, hist] : m_1DhistVect ) {
        compare( hist, hist->GetName() );
    }
    for ( const auto& [info, hist] : m_2DhistVect ) {
        compare( hist, hist->GetName() );
    }

    if ( m_mixedHist ) {
        compare( m_mixedHist, "mixed" );
    }
    std::cout << std::string( 114, '-' ) << std::endl;

    refFile->Close();
}
