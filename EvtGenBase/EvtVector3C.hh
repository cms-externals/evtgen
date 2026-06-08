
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

#ifndef EVTVECTOR3C_N
#define EVTVECTOR3C_N

#include "EvtGenBase/EvtComplex.hh"
#include "EvtGenBase/EvtVector3R.hh"

#include <iosfwd>

/**
 * @class EvtVector3C
 * @brief Three-component complex-valued vector in Euclidean space.
 *
 * @details Stores a 3-vector @f$(x, y, z)@f$ with EvtComplex components and provides
 * the same arithmetic interface as EvtVector3R, extended to complex scalars
 * and mixed real/complex dot products.
 *
 * Components are accessed by zero-based index: 0 → x, 1 → y, 2 → z.
 *
 * An EvtVector3R can be implicitly converted to EvtVector3C (the converting
 * constructor promotes each real component to a complex number with zero
 * imaginary part).
 *
 * ### Dot products via `operator*`
 * The `operator*` overloads compute the **bilinear** (not sesquilinear) dot
 * product — no conjugation is applied. To obtain the Hermitian inner product
 * use `v.conj() * w` or `v * w.conj()`.
 *
 * | Expression | Result type | Meaning |
 * |---|---|---|
 * | `c * v`, `v * c` | EvtVector3C | complex scalar multiplication |
 * | `c * vR` | EvtVector3C | promotes @p vR, then scales |
 * | `vR * vC`, `vC * vR` | EvtComplex | bilinear dot product |
 * | `vC * vC` | EvtComplex | bilinear dot product |
 * | `v1 + v2`, `v1 - v2` | EvtVector3C | component-wise arithmetic |
 * | `rotateEuler(v, φ, θ, ψ)` | EvtVector3C | ZYZ Euler rotation (copy) |
 * | `s << v` | — | stream as `(x,y,z)` |
 */
class EvtVector3C final {
    /**
     * Return a copy of @p v rotated by ZYZ Euler angles.
     *
     * @see applyRotateEuler()
     */
    friend EvtVector3C rotateEuler( const EvtVector3C& v, double phi,
                                    double theta, double ksi );

    /**
     * Complex scalar multiplication: @f$ c \cdot \mathbf{v}_2 @f$.
     */
    inline friend EvtVector3C operator*( const EvtComplex& c,
                                         const EvtVector3C& v2 );
    /**
     * Promote real vector and scale: @f$ c \cdot \mathbf{v}_2 @f$.
     */
    inline friend EvtVector3C operator*( const EvtComplex& c,
                                         const EvtVector3R& v2 );
    /**
     * Bilinear dot product of a real and a complex vector.
     */
    inline friend EvtComplex operator*( const EvtVector3R& v1,
                                        const EvtVector3C& v2 );
    /**
     * Bilinear dot product of a complex and a real vector.
     */
    inline friend EvtComplex operator*( const EvtVector3C& v1,
                                        const EvtVector3R& v2 );
    /**
     * Bilinear dot product of two complex vectors.
     */
    inline friend EvtComplex operator*( const EvtVector3C& v1,
                                        const EvtVector3C& v2 );
    /**
     * Component-wise addition.
     */
    inline friend EvtVector3C operator+( const EvtVector3C& v1,
                                         const EvtVector3C& v2 );
    /**
     * Component-wise subtraction.
     */
    inline friend EvtVector3C operator-( const EvtVector3C& v1,
                                         const EvtVector3C& v2 );
    /**
     * Complex scalar multiplication: @f$ \mathbf{v}_1 \cdot c @f$.
     */
    inline friend EvtVector3C operator*( const EvtVector3C& v1,
                                         const EvtComplex& c );

  public:
    /**
     * Default constructor — initialises all components to zero.
     */
    EvtVector3C();
    /**
     * Construct from three complex components.
     *
     * @param x  x-component.
     * @param y  y-component.
     * @param z  z-component.
     */
    EvtVector3C( const EvtComplex& x, const EvtComplex& y, const EvtComplex& z );

    /**
     * Converting constructor from EvtVector3R.
     *
     * Each component of @p v1 is promoted to a complex number with zero
     * imaginary part.
     */
    inline EvtVector3C( const EvtVector3R& v1 );

    /**
     * Set a single component by zero-based index.
     *
     * @param i  Component index: 0 = x, 1 = y, 2 = z.
     * @param c  New value.
     */
    inline void set( const int i, const EvtComplex& c );
    /**
     * Set all three components from complex values.
     */
    inline void set( const EvtComplex& x, const EvtComplex& y,
                     const EvtComplex& z );
    /**
     * Set all three components from real values (imaginary parts = 0).
     */
    inline void set( double x, double y, double z );

    /**
     * Scale this vector in-place: @f$ \mathbf{v} \mathrel{*}= c @f$.
     */
    inline EvtVector3C& operator*=( const EvtComplex& c );
    /**
     * Divide this vector in-place: @f$ \mathbf{v} \mathrel{/}= c @f$.
     */
    inline EvtVector3C& operator/=( const EvtComplex& c );
    /**
     * Add @p v2 to this vector in-place.
     */
    inline EvtVector3C& operator+=( const EvtVector3C& v2 );
    /**
     * Subtract @p v2 from this vector in-place.
     */
    inline EvtVector3C& operator-=( const EvtVector3C& v2 );

    /**
     * Apply an in-place ZYZ Euler rotation.
     *
     * Rotates @c *this using the same ZYZ convention as EvtVector3R:
     * @f$ R = R_z(\phi)\, R_y(\theta)\, R_z(\psi) @f$.
     * @param phi    First rotation angle around the z-axis (radians).
     * @param theta  Rotation angle around the (new) y-axis (radians).
     * @param ksi    Second rotation angle around the (new) z-axis (radians).
     */
    void applyRotateEuler( double phi, double theta, double ksi );

    /**
     * Return a single component by zero-based index.
     *
     * @param i  Component index: 0 = x, 1 = y, 2 = z.
     */
    inline const EvtComplex& get( int i ) const;

    /**
     * Return the component-wise complex conjugate.
     *
     * Use `v.conj() * w` to compute the Hermitian inner product.
     */
    inline EvtVector3C conj() const;

    /**
     * Cross product: @f$ \mathbf{v} \times \mathbf{v}_2 @f$.
     */
    EvtVector3C cross( const EvtVector3C& v2 );

    /**
     * Stream the vector as `(x,y,z)`.
     */
    friend std::ostream& operator<<( std::ostream& c, const EvtVector3C& v );

    /**
     * Bilinear dot product with @p p2.
     *
     * @note Declared but not defined — do not call.
     */
    double dot( const EvtVector3C& p2 );

  private:
    EvtComplex m_v[3];    ///< Components: m_v[0]=x, m_v[1]=y, m_v[2]=z.
};

inline EvtVector3C::EvtVector3C( const EvtVector3R& v1 )
{
    m_v[0] = EvtComplex( v1.get( 0 ), 0.0 );
    m_v[1] = EvtComplex( v1.get( 1 ), 0.0 );
    m_v[2] = EvtComplex( v1.get( 2 ), 0.0 );
}

inline void EvtVector3C::set( const int i, const EvtComplex& c )
{
    m_v[i] = c;
}

inline void EvtVector3C::set( const EvtComplex& x, const EvtComplex& y,
                              const EvtComplex& z )
{
    m_v[0] = x;
    m_v[1] = y;
    m_v[2] = z;
}

inline void EvtVector3C::set( double x, double y, double z )
{
    m_v[0] = EvtComplex( x );
    m_v[1] = EvtComplex( y );
    m_v[2] = EvtComplex( z );
}

inline const EvtComplex& EvtVector3C::get( int i ) const
{
    return m_v[i];
}

inline EvtVector3C& EvtVector3C::operator*=( const EvtComplex& c )
{
    m_v[0] *= c;
    m_v[1] *= c;
    m_v[2] *= c;
    return *this;
}

inline EvtVector3C& EvtVector3C::operator/=( const EvtComplex& c )
{
    m_v[0] /= c;
    m_v[1] /= c;
    m_v[2] /= c;
    return *this;
}

inline EvtVector3C& EvtVector3C::operator+=( const EvtVector3C& v2 )
{
    m_v[0] += v2.m_v[0];
    m_v[1] += v2.m_v[1];
    m_v[2] += v2.m_v[2];
    return *this;
}

inline EvtVector3C& EvtVector3C::operator-=( const EvtVector3C& v2 )
{
    m_v[0] -= v2.m_v[0];
    m_v[1] -= v2.m_v[1];
    m_v[2] -= v2.m_v[2];
    return *this;
}

inline EvtVector3C operator+( const EvtVector3C& v1, const EvtVector3C& v2 )
{
    return EvtVector3C( v1 ) += v2;
}

inline EvtVector3C operator-( const EvtVector3C& v1, const EvtVector3C& v2 )
{
    return EvtVector3C( v1 ) -= v2;
}

inline EvtVector3C operator*( const EvtVector3C& v1, const EvtComplex& c )
{
    return EvtVector3C( v1 ) *= c;
}

inline EvtVector3C operator*( const EvtComplex& c, const EvtVector3C& v2 )
{
    return EvtVector3C( v2 ) *= c;
}

inline EvtVector3C operator*( const EvtComplex& c, const EvtVector3R& v2 )
{
    return EvtVector3C( v2 ) *= c;
}

inline EvtComplex operator*( const EvtVector3R& v1, const EvtVector3C& v2 )
{
    return v1.get( 0 ) * v2.m_v[0] + v1.get( 1 ) * v2.m_v[1] +
           v1.get( 2 ) * v2.m_v[2];
}

inline EvtComplex operator*( const EvtVector3C& v1, const EvtVector3R& v2 )
{
    return v1.m_v[0] * v2.get( 0 ) + v1.m_v[1] * v2.get( 1 ) +
           v1.m_v[2] * v2.get( 2 );
}

inline EvtComplex operator*( const EvtVector3C& v1, const EvtVector3C& v2 )
{
    return v1.m_v[0] * v2.m_v[0] + v1.m_v[1] * v2.m_v[1] + v1.m_v[2] * v2.m_v[2];
}

inline EvtVector3C EvtVector3C::conj() const
{
    return EvtVector3C( ::conj( m_v[0] ), ::conj( m_v[1] ), ::conj( m_v[2] ) );
}

#endif
