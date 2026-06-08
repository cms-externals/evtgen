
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

#ifndef EVTCOMPLEX_HH
#define EVTCOMPLEX_HH

#include "EvtGenBase/EvtConst.hh"

#include <cmath>
#include <iostream>

/**
 * @class EvtComplex
 * @brief Custom complex number class used throughout EvtGen.
 *
 * @details Represents a complex number \f$ z = a + bi \f$ stored as two @c double
 * values. The class provides the full set of arithmetic operators
 * (@c +, @c -, @c *, @c /) for complex–complex and complex–real operands,
 * compound assignment variants, and a collection of free-function
 * utilities (@c conj, @c abs, @c abs2, @c arg, @c real, @c imag, @c exp).
 *
 * @note This class predates and does not use @c std::complex<double>.
 * It is used in preference to the standard library type throughout
 * the EvtGen codebase.
 *
 * Convenience pointer typedefs are provided:
 * @code
 * typedef EvtComplex*       EvtComplexPtr;
 * typedef EvtComplexPtr*    EvtComplexPtrPtr;
 * typedef EvtComplexPtrPtr* EvtComplexPtrPtrPtr;
 * @endcode
 */
class EvtComplex {
    /// @name Arithmetic friend operators
    /// @{

    /**
     * Multiply real scalar by complex: \f$ d \cdot c \f$.
     */
    inline friend EvtComplex operator*( double d, const EvtComplex& c );
    /**
     * Multiply complex by real scalar: \f$ c \cdot d \f$.
     */
    inline friend EvtComplex operator*( const EvtComplex& c, double d );
    /**
     * Divide complex by real scalar: \f$ c / d \f$.
     */
    inline friend EvtComplex operator/( const EvtComplex& c, double d );
    /**
     * Divide real scalar by complex: \f$ d / c \f$.
     */
    inline friend EvtComplex operator/( double d, const EvtComplex& c );
    /**
     * Multiply two complex numbers: \f$ c_1 \cdot c_2 \f$.
     */
    inline friend EvtComplex operator*( const EvtComplex& c1,
                                        const EvtComplex& c2 );
    /**
     * Divide two complex numbers: \f$ c_1 / c_2 \f$.
     */
    inline friend EvtComplex operator/( const EvtComplex& c1,
                                        const EvtComplex& c2 );
    /**
     * Add two complex numbers: \f$ c_1 + c_2 \f$.
     */
    inline friend EvtComplex operator+( const EvtComplex& c1,
                                        const EvtComplex& c2 );
    /**
     * Subtract two complex numbers: \f$ c_1 - c_2 \f$.
     */
    inline friend EvtComplex operator-( const EvtComplex& c1,
                                        const EvtComplex& c2 );
    /**
     * Unary negation: \f$ -c \f$.
     */
    inline friend EvtComplex operator-( const EvtComplex& c );

    /// @}
    /// @name Mathematical free functions
    /// @{

    /**
     * Complex conjugate: \f$ \bar{c} = \mathrm{Re}(c) - i\,\mathrm{Im}(c) \f$.
     */
    inline friend EvtComplex conj( const EvtComplex& c );
    /**
     * Modulus (absolute value): \f$ |c| = \sqrt{a^2 + b^2} \f$.
     *
     * Returns 0 if \f$ a^2 + b^2 \leq 0 \f$ to guard against
     * floating-point underflow before the square root.
     */
    inline friend double abs( const EvtComplex& c );
    /**
     * Squared modulus: \f$ |c|^2 = a^2 + b^2 \f$.
     *
     * Avoids the square root of abs(); useful when only the
     * magnitude squared is needed.
     */
    inline friend double abs2( const EvtComplex& c );
    /**
     * Phase angle in radians: \f$ \arg(c) = \mathrm{atan2}(b, a) \f$.
     *
     * Returns 0 for \f$ c = 0 \f$; returns \f$ \pm\pi/2 \f$ for
     * purely imaginary values.
     */
    inline friend double arg( const EvtComplex& c );
    /**
     * Real part: \f$ \mathrm{Re}(c) = a \f$.
     */
    inline friend double real( const EvtComplex& c );
    /**
     * Imaginary part: \f$ \mathrm{Im}(c) = b \f$.
     */
    inline friend double imag( const EvtComplex& c );
    /**
     * Complex exponential using Euler's formula:
     *
     * \f$ e^{a+bi} = e^a (\cos b + i \sin b) \f$.
     */
    inline friend EvtComplex exp( const EvtComplex& c );

    /// @}

    /**
     * Stream insertion operator. Formats as @c (real,imag).
     */
    friend std::ostream& operator<<( std::ostream& s, const EvtComplex& c );

  public:
    /**
     * Default constructor. Initialises to \f$ 0 + 0i \f$.
     */
    EvtComplex() : m_rpart( 0.0 ), m_ipart( 0.0 ) {}

    /**
     * Construct from real and imaginary parts.
     *
     * @param rpart  Real part.
     * @param ipart  Imaginary part (defaults to 0, allowing implicit
     * conversion from @c double).
     */
    EvtComplex( double rpart, double ipart = 0.0 ) :
        m_rpart( rpart ), m_ipart( ipart )
    {
    }

    /**
     * Copy constructor.
     */
    EvtComplex( const EvtComplex& c ) :
        m_rpart( c.m_rpart ), m_ipart( c.m_ipart )
    {
    }

    /// @name Compound assignment operators
    /// @{

    /**
     * Multiply in place by real scalar.
     */
    inline EvtComplex& operator*=( double d );
    /**
     * Divide in place by real scalar.
     */
    inline EvtComplex& operator/=( double d );
    /**
     * Multiply in place by complex number.
     */
    EvtComplex& operator*=( EvtComplex c );
    /**
     * Divide in place by complex number.
     */
    EvtComplex& operator/=( EvtComplex c );
    /**
     * Copy assignment.
     */
    inline EvtComplex& operator=( const EvtComplex& c );
    /**
     * Add complex number in place.
     */
    inline EvtComplex& operator+=( const EvtComplex& c );
    /**
     * Subtract complex number in place.
     */
    inline EvtComplex& operator-=( const EvtComplex& c );
    /**
     * Add real scalar to real part in place.
     */
    inline EvtComplex& operator+=( double d );
    /**
     * Subtract real scalar from real part in place.
     */
    inline EvtComplex& operator-=( double d );

    /// @}
    /// @name Equality operators
    /// @{

    /**
     * Equality: true if both real and imaginary parts are equal.
     */
    inline int operator==( const EvtComplex c );
    /**
     * Inequality: true if either part differs.
     */
    inline int operator!=( const EvtComplex c );

    /// @}

  private:
    double m_rpart;    ///< Real part.
    double m_ipart;    ///< Imaginary part.
};

/**
 * Pointer to EvtComplex.
 */
typedef EvtComplex* EvtComplexPtr;
/**
 * Pointer to EvtComplexPtr.
 */
typedef EvtComplexPtr* EvtComplexPtrPtr;
/**
 * Pointer to EvtComplexPtrPtr.
 */
typedef EvtComplexPtrPtr* EvtComplexPtrPtrPtr;

EvtComplex& EvtComplex::operator=( const EvtComplex& c )
{
    m_rpart = c.m_rpart;
    m_ipart = c.m_ipart;

    return *this;
}

EvtComplex& EvtComplex::operator+=( const EvtComplex& c )
{
    m_rpart += c.m_rpart;
    m_ipart += c.m_ipart;

    return *this;
}

EvtComplex& EvtComplex::operator-=( const EvtComplex& c )
{
    m_rpart -= c.m_rpart;
    m_ipart -= c.m_ipart;

    return *this;
}

EvtComplex& EvtComplex::operator+=( double d )
{
    m_rpart += d;

    return *this;
}

EvtComplex& EvtComplex::operator-=( double d )
{
    m_rpart -= d;

    return *this;
}

EvtComplex operator*( double d, const EvtComplex& c )
{
    return EvtComplex( c.m_rpart * d, c.m_ipart * d );
}

EvtComplex operator*( const EvtComplex& c, double d )
{
    return EvtComplex( c.m_rpart * d, c.m_ipart * d );
}

EvtComplex operator/( const EvtComplex& c, double d )
{
    return EvtComplex( c.m_rpart / d, c.m_ipart / d );
}

EvtComplex& EvtComplex::operator*=( double d )
{
    m_rpart *= d;
    m_ipart *= d;

    return *this;
}

EvtComplex& EvtComplex::operator/=( double d )
{
    m_rpart /= d;
    m_ipart /= d;

    return *this;
}

EvtComplex operator/( double d, const EvtComplex& c )
{
    double Num = d / ( c.m_rpart * c.m_rpart + c.m_ipart * c.m_ipart );

    return EvtComplex( Num * c.m_rpart, -Num * c.m_ipart );
}

EvtComplex operator/( const EvtComplex& c1, const EvtComplex& c2 )
{
    double inv = 1.0 / ( c2.m_rpart * c2.m_rpart + c2.m_ipart * c2.m_ipart );

    return EvtComplex(
        inv * ( c1.m_rpart * c2.m_rpart + c1.m_ipart * c2.m_ipart ),
        inv * ( c1.m_ipart * c2.m_rpart - c1.m_rpart * c2.m_ipart ) );
}

EvtComplex operator*( const EvtComplex& c1, const EvtComplex& c2 )
{
    return EvtComplex( c1.m_rpart * c2.m_rpart - c1.m_ipart * c2.m_ipart,
                       c1.m_rpart * c2.m_ipart + c1.m_ipart * c2.m_rpart );
}

EvtComplex operator-( const EvtComplex& c1, const EvtComplex& c2 )
{
    return EvtComplex( c1.m_rpart - c2.m_rpart, c1.m_ipart - c2.m_ipart );
}

EvtComplex operator+( const EvtComplex& c1, const EvtComplex& c2 )
{
    return EvtComplex( c1.m_rpart + c2.m_rpart, c1.m_ipart + c2.m_ipart );
}

int EvtComplex::operator==( const EvtComplex c )
{
    return m_rpart == c.m_rpart && m_ipart == c.m_ipart;
}

int EvtComplex::operator!=( const EvtComplex c )
{
    return m_rpart != c.m_rpart || m_ipart != c.m_ipart;
}

EvtComplex operator-( const EvtComplex& c )
{
    return EvtComplex( -c.m_rpart, -c.m_ipart );
}

EvtComplex conj( const EvtComplex& c )
{
    return EvtComplex( c.m_rpart, -c.m_ipart );
}

double abs( const EvtComplex& c )
{
    double c2 = c.m_rpart * c.m_rpart + c.m_ipart * c.m_ipart;
    if ( c2 <= 0.0 )
        return 0.0;
    return sqrt( c2 );
}

double abs2( const EvtComplex& c )
{
    return c.m_rpart * c.m_rpart + c.m_ipart * c.m_ipart;
}

double arg( const EvtComplex& c )
{
    if ( ( c.m_rpart == 0 ) && ( c.m_ipart == 0 ) ) {
        return 0.0;
    }
    if ( c.m_rpart == 0 ) {
        if ( c.m_ipart > 0 ) {
            return EvtConst::pi / 2;
        } else {
            return -EvtConst::pi / 2;
        }
    } else {
        return atan2( c.m_ipart, c.m_rpart );
    }
}

double real( const EvtComplex& c )
{
    return c.m_rpart;
}

double imag( const EvtComplex& c )
{
    return c.m_ipart;
}

EvtComplex exp( const EvtComplex& c )
{
    return exp( c.m_rpart ) * EvtComplex( cos( c.m_ipart ), sin( c.m_ipart ) );
}

#endif
