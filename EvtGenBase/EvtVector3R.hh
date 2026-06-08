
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

#ifndef EVTVECTOR3R_HH
#define EVTVECTOR3R_HH

#include <iosfwd>

/**
 * @class EvtVector3R
 * @brief Three-component real-valued vector in Euclidean space.
 *
 * @details Stores a 3-vector @f$(x, y, z)@f$ with @c double precision and provides
 * arithmetic operators, Euler-angle rotation, and standard vector products.
 *
 * Components are accessed by zero-based index: 0 → x, 1 → y, 2 → z.
 *
 * ### Free-function operators
 * | Expression | Result |
 * |---|---|
 * | `v * c`, `c * v` | scalar multiplication |
 * | `v / c`          | scalar division |
 * | `v1 * v2`        | dot product (same as `v1.dot(v2)`) |
 * | `v1 + v2`        | component-wise addition |
 * | `v1 - v2`        | component-wise subtraction |
 * | `cross(v1, v2)`  | cross product |
 * | `rotateEuler(v, φ, θ, ψ)` | rotated copy (ZYZ Euler angles) |
 * | `s << v`         | stream as `(x,y,z)` |
 */
class EvtVector3R final {
    /**
     * Return a copy of @p v rotated by ZYZ Euler angles @p phi, @p theta, @p ksi.
     *
     * @see applyRotateEuler()
     */
    friend EvtVector3R rotateEuler( const EvtVector3R& v, double phi,
                                    double theta, double ksi );

    /**
     * Scalar multiplication: @f$ c \cdot \mathbf{v}_2 @f$.
     */
    inline friend EvtVector3R operator*( double c, const EvtVector3R& v2 );
    /**
     * Dot product: @f$ \mathbf{v}_1 \cdot \mathbf{v}_2 @f$.
     */
    inline friend double operator*( const EvtVector3R& v1, const EvtVector3R& v2 );
    /**
     * Component-wise addition.
     */
    inline friend EvtVector3R operator+( const EvtVector3R& v1,
                                         const EvtVector3R& v2 );
    /**
     * Component-wise subtraction.
     */
    inline friend EvtVector3R operator-( const EvtVector3R& v1,
                                         const EvtVector3R& v2 );
    /**
     * Scalar multiplication: @f$ \mathbf{v}_1 \cdot c @f$.
     */
    inline friend EvtVector3R operator*( const EvtVector3R& v1, double c );
    /**
     * Scalar division: @f$ \mathbf{v}_1 / c @f$.
     */
    inline friend EvtVector3R operator/( const EvtVector3R& v1, double c );
    /**
     * Cross product: @f$ \mathbf{v}_1 \times \mathbf{v}_2 @f$.
     */
    friend EvtVector3R cross( const EvtVector3R& v1, const EvtVector3R& v2 );

  public:
    /**
     * Default constructor — initialises all components to zero.
     */
    EvtVector3R();
    /**
     * Construct from explicit Cartesian components.
     *
     * @param x  x-component.
     * @param y  y-component.
     * @param z  z-component.
     */
    EvtVector3R( double x, double y, double z );

    /**
     * Scale this vector in-place: @f$ \mathbf{v} \mathrel{*}= c @f$.
     */
    inline EvtVector3R& operator*=( const double c );
    /**
     * Divide this vector in-place: @f$ \mathbf{v} \mathrel{/}= c @f$.
     */
    inline EvtVector3R& operator/=( const double c );
    /**
     * Add @p v2 to this vector in-place.
     */
    inline EvtVector3R& operator+=( const EvtVector3R& v2 );
    /**
     * Subtract @p v2 from this vector in-place.
     */
    inline EvtVector3R& operator-=( const EvtVector3R& v2 );

    /**
     * Set a single component by zero-based index.
     *
     * @param i  Component index: 0 = x, 1 = y, 2 = z.
     * @param d  New value.
     */
    inline void set( int i, double d );
    /**
     * Set all three components at once.
     */
    inline void set( double x, double y, double z );

    /**
     * Apply an in-place ZYZ Euler rotation.
     *
     * Rotates @c *this by the ZYZ Euler angles:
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
    inline double get( int i ) const;

    /**
     * Stream the vector as `(x,y,z)`.
     */
    friend std::ostream& operator<<( std::ostream& s, const EvtVector3R& v );

    /**
     * Dot product with @p v2.
     *
     * Equivalent to the free-function `operator*(v1, v2)`.
     */
    double dot( const EvtVector3R& v2 );

    /**
     * Euclidean magnitude @f$ |\mathbf{v}| = \sqrt{x^2+y^2+z^2} @f$.
     */
    double d3mag() const;

  private:
    double m_v[3];    ///< Components: m_v[0]=x, m_v[1]=y, m_v[2]=z.
};

inline EvtVector3R& EvtVector3R::operator*=( const double c )
{
    m_v[0] *= c;
    m_v[1] *= c;
    m_v[2] *= c;
    return *this;
}

inline EvtVector3R& EvtVector3R::operator/=( const double c )
{
    m_v[0] /= c;
    m_v[1] /= c;
    m_v[2] /= c;
    return *this;
}

inline EvtVector3R& EvtVector3R::operator+=( const EvtVector3R& v2 )
{
    m_v[0] += v2.m_v[0];
    m_v[1] += v2.m_v[1];
    m_v[2] += v2.m_v[2];
    return *this;
}

inline EvtVector3R& EvtVector3R::operator-=( const EvtVector3R& v2 )
{
    m_v[0] -= v2.m_v[0];
    m_v[1] -= v2.m_v[1];
    m_v[2] -= v2.m_v[2];
    return *this;
}

inline EvtVector3R operator*( double c, const EvtVector3R& v2 )
{
    return EvtVector3R( v2 ) *= c;
}

inline EvtVector3R operator*( const EvtVector3R& v1, double c )
{
    return EvtVector3R( v1 ) *= c;
}

inline EvtVector3R operator/( const EvtVector3R& v1, double c )
{
    return EvtVector3R( v1 ) /= c;
}

inline double operator*( const EvtVector3R& v1, const EvtVector3R& v2 )
{
    return v1.m_v[0] * v2.m_v[0] + v1.m_v[1] * v2.m_v[1] + v1.m_v[2] * v2.m_v[2];
}

inline EvtVector3R operator+( const EvtVector3R& v1, const EvtVector3R& v2 )
{
    return EvtVector3R( v1 ) += v2;
}

inline EvtVector3R operator-( const EvtVector3R& v1, const EvtVector3R& v2 )
{
    return EvtVector3R( v1 ) -= v2;
}

inline double EvtVector3R::get( int i ) const
{
    return m_v[i];
}

inline void EvtVector3R::set( int i, double d )
{
    m_v[i] = d;
}

inline void EvtVector3R::set( double x, double y, double z )
{
    m_v[0] = x;
    m_v[1] = y;
    m_v[2] = z;
}

#endif
