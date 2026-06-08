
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

#ifndef EVTVECTOR4C_HH
#define EVTVECTOR4C_HH

/// @addtogroup EvtGenBase
/// @{

#include "EvtGenBase/EvtComplex.hh"
#include "EvtGenBase/EvtVector3C.hh"
#include "EvtGenBase/EvtVector4R.hh"

#include <iosfwd>

/**
 * @class EvtVector4C
 * @brief Four-component complex-valued Lorentz vector.
 *
 * @details Stores a 4-vector @f$(e, p_x, p_y, p_z)@f$ with EvtComplex components.
 * All inner products use the **Minkowski metric @f$(+,-,-,-)@f$**:
 * @f[
 *   v \cdot w \;=\; v_0 w_0 - v_1 w_1 - v_2 w_2 - v_3 w_3
 * @f]
 * This contraction is implemented by both `cont()` and the `operator*`
 * vector–vector overloads.
 *
 * Components are accessed by zero-based index:
 * 0 → energy/time, 1 → @f$p_x@f$, 2 → @f$p_y@f$, 3 → @f$p_z@f$.
 *
 * An EvtVector4R can be implicitly converted to EvtVector4C via the
 * converting constructor (each real component gets zero imaginary part).
 *
 * ### Free-function operators and utilities
 * | Expression | Result type | Meaning |
 * |---|---|---|
 * | `d * v` | EvtVector4C | real scalar multiplication |
 * | `c * v`, `v * c` | EvtVector4C | complex scalar multiplication |
 * | `c * vR` | EvtVector4C | promotes @p vR, then scales |
 * | `vR * vC`, `vC * vR` | EvtComplex | Minkowski inner product |
 * | `vC * vC` | EvtComplex | Minkowski inner product |
 * | `v1 + v2`, `v1 - v2` | EvtVector4C | component-wise arithmetic |
 * | `rotateEuler(v, φ, θ, ψ)` | EvtVector4C | ZYZ rotation of spatial part (copy) |
 * | `boostTo(v, p4)` | EvtVector4C | Lorentz boost to rest frame of @p p4 (copy) |
 * | `boostTo(v, β)` | EvtVector4C | Lorentz boost with velocity @p β (copy) |
 * | `s << v` | — | stream as `(e,px,py,pz)` |
 */
class EvtVector4C final {
    /**
     * Real scalar multiplication: @f$ d \cdot \mathbf{v}_2 @f$.
     */
    inline friend EvtVector4C operator*( double d, const EvtVector4C& v2 );
    /**
     * Complex scalar multiplication: @f$ c \cdot \mathbf{v}_2 @f$.
     */
    inline friend EvtVector4C operator*( const EvtComplex& c,
                                         const EvtVector4C& v2 );
    /**
     * Complex scalar multiplication: @f$ \mathbf{v}_2 \cdot c @f$.
     */
    inline friend EvtVector4C operator*( const EvtVector4C& v2,
                                         const EvtComplex& c );
    /**
     * Promote real 4-vector and scale: @f$ c \cdot \mathbf{v}_2 @f$.
     */
    inline friend EvtVector4C operator*( const EvtComplex& c,
                                         const EvtVector4R& v2 );
    /**
     * Minkowski inner product of a real and a complex 4-vector.
     */
    inline friend EvtComplex operator*( const EvtVector4R& v1,
                                        const EvtVector4C& v2 );
    /**
     * Minkowski inner product of a complex and a real 4-vector.
     */
    inline friend EvtComplex operator*( const EvtVector4C& v1,
                                        const EvtVector4R& v2 );
    /**
     * Minkowski inner product of two complex 4-vectors.
     */
    inline friend EvtComplex operator*( const EvtVector4C& v1,
                                        const EvtVector4C& v2 );
    /**
     * Component-wise addition.
     */
    friend EvtVector4C operator+( const EvtVector4C& v1, const EvtVector4C& v2 );
    /**
     * Component-wise subtraction.
     */
    friend EvtVector4C operator-( const EvtVector4C& v1, const EvtVector4C& v2 );

  public:
    /**
     * Default constructor — initialises all four components to zero.
     */
    EvtVector4C();
    /**
     * Construct from four complex components.
     *
     * @param e   Energy / time component (index 0).
     * @param px  x-momentum component (index 1).
     * @param py  y-momentum component (index 2).
     * @param pz  z-momentum component (index 3).
     */
    EvtVector4C( const EvtComplex& e, const EvtComplex& px,
                 const EvtComplex& py, const EvtComplex& pz );

    /**
     * Converting constructor from EvtVector4R.
     *
     * Each component of @p v1 is promoted to a complex number with zero
     * imaginary part.
     */
    inline EvtVector4C( const EvtVector4R& v1 );

    /**
     * Set a single component by zero-based index.
     *
     * @param i  Component index: 0 = e, 1 = px, 2 = py, 3 = pz.
     * @param c  New value.
     */
    inline void set( int i, const EvtComplex& c );
    /**
     * Set all four components from complex values.
     *
     * @param e   Energy component.
     * @param px  x-momentum component.
     * @param py  y-momentum component.
     * @param pz  z-momentum component.
     */
    inline void set( const EvtComplex& e, const EvtComplex& px,
                     const EvtComplex& py, const EvtComplex& pz );
    /**
     * Set all four components from real values (imaginary parts = 0).
     */
    inline void set( double e, double px, double py, double pz );

    /**
     * Return a single component by zero-based index.
     *
     * @param i  Component index: 0 = e, 1 = px, 2 = py, 3 = pz.
     */
    inline const EvtComplex& get( int i ) const;

    /**
     * Minkowski contraction with @p v4.
     *
     * Returns @f$ v_0 w_0 - v_1 w_1 - v_2 w_2 - v_3 w_3 @f$.
     * Equivalent to the `operator*(v1, v2)` overloads for 4-vectors.
     */
    inline EvtComplex cont( const EvtVector4C& v4 ) const;

    /**
     * Return the component-wise complex conjugate.
     *
     * Use `v.conj() * w` to compute the conjugate Minkowski inner product.
     */
    inline EvtVector4C conj() const;

    /**
     * Return the spatial 3-vector part as EvtVector3C.
     *
     * Returns @f$(v_1, v_2, v_3)@f$; the energy component @f$v_0@f$ is dropped.
     */
    EvtVector3C vec() const;

    /**
     * Subtract @p v2 from this vector in-place.
     */
    inline EvtVector4C& operator-=( const EvtVector4C& v2 );
    /**
     * Add @p v2 to this vector in-place.
     */
    inline EvtVector4C& operator+=( const EvtVector4C& v2 );
    /**
     * Scale this vector in-place: @f$ \mathbf{v} \mathrel{*}= c @f$.
     */
    inline EvtVector4C& operator*=( const EvtComplex& c );

    /**
     * Apply an in-place ZYZ Euler rotation to the spatial components.
     *
     * The energy component @f$v_0@f$ is left unchanged.
     * Uses the same ZYZ convention as EvtVector3C::applyRotateEuler():
     * @f$ R = R_z(\phi)\, R_y(\theta)\, R_z(\psi) @f$.
     * @param alpha  First rotation angle around the z-axis (radians).
     * @param beta   Rotation angle around the (new) y-axis (radians).
     * @param gamma  Second rotation angle around the (new) z-axis (radians).
     */
    void applyRotateEuler( double alpha, double beta, double gamma );

    /**
     * Apply an in-place Lorentz boost to the rest frame of @p p4.
     *
     * The boost velocity is extracted as
     * @f$ \mathbf{\beta} = (p_x/e,\, p_y/e,\, p_z/e) @f$,
     * then delegates to `applyBoostTo(const EvtVector3R&)`.
     * @note Unlike EvtVector4R::applyBoostTo(), there is no @p inverse parameter.
     * @param p4  4-momentum of the frame to boost into.
     */
    void applyBoostTo( const EvtVector4R& p4 );

    /**
     * Apply an in-place Lorentz boost with velocity @p boost.
     *
     * A zero boost vector (@f$|\mathbf{\beta}|=0@f$) is a no-op.
     * Aborts (via @c assert) if @f$ |\mathbf{\beta}| \geq 1 @f$.
     * @note Unlike EvtVector4R::applyBoostTo(), there is no @p inverse parameter
     * and an out-of-range @p boost triggers an assertion rather than being
     * silently skipped.
     * @param boost  3-velocity @f$ \mathbf{\beta} = \mathbf{v}/c @f$.
     */
    void applyBoostTo( const EvtVector3R& boost );

    /**
     * Stream the vector as `(e,px,py,pz)`.
     */
    friend std::ostream& operator<<( std::ostream& s, const EvtVector4C& v );

  private:
    EvtComplex m_v[4];    ///< Components: m_v[0]=e, m_v[1]=px, m_v[2]=py, m_v[3]=pz.
};

/**
 * Return a copy of @p e rotated by ZYZ Euler angles.
 *
 * @see EvtVector4C::applyRotateEuler()
 */
EvtVector4C rotateEuler( const EvtVector4C& e, double alpha, double beta,
                         double gamma );
/**
 * Return a copy of @p e boosted to the rest frame of @p p4.
 *
 * @see EvtVector4C::applyBoostTo(const EvtVector4R&)
 */
EvtVector4C boostTo( const EvtVector4C& e, const EvtVector4R p4 );
/**
 * Return a copy of @p e boosted with velocity @p boost.
 *
 * @see EvtVector4C::applyBoostTo(const EvtVector3R&)
 */
EvtVector4C boostTo( const EvtVector4C& e, const EvtVector3R boost );

inline EvtVector4C& EvtVector4C::operator+=( const EvtVector4C& v2 )
{
    m_v[0] += v2.m_v[0];
    m_v[1] += v2.m_v[1];
    m_v[2] += v2.m_v[2];
    m_v[3] += v2.m_v[3];

    return *this;
}

inline EvtVector4C& EvtVector4C::operator-=( const EvtVector4C& v2 )
{
    m_v[0] -= v2.m_v[0];
    m_v[1] -= v2.m_v[1];
    m_v[2] -= v2.m_v[2];
    m_v[3] -= v2.m_v[3];

    return *this;
}

inline void EvtVector4C::set( int i, const EvtComplex& c )
{
    m_v[i] = c;
}

inline EvtVector3C EvtVector4C::vec() const
{
    return EvtVector3C( m_v[1], m_v[2], m_v[3] );
}

inline void EvtVector4C::set( const EvtComplex& e, const EvtComplex& p1,
                              const EvtComplex& p2, const EvtComplex& p3 )
{
    m_v[0] = e;
    m_v[1] = p1;
    m_v[2] = p2;
    m_v[3] = p3;
}

inline void EvtVector4C::set( double e, double p1, double p2, double p3 )
{
    m_v[0] = EvtComplex( e );
    m_v[1] = EvtComplex( p1 );
    m_v[2] = EvtComplex( p2 );
    m_v[3] = EvtComplex( p3 );
}

inline const EvtComplex& EvtVector4C::get( int i ) const
{
    return m_v[i];
}

inline EvtVector4C operator+( const EvtVector4C& v1, const EvtVector4C& v2 )
{
    return EvtVector4C( v1 ) += v2;
}

inline EvtVector4C operator-( const EvtVector4C& v1, const EvtVector4C& v2 )
{
    return EvtVector4C( v1 ) -= v2;
}

inline EvtComplex EvtVector4C::cont( const EvtVector4C& v4 ) const
{
    return m_v[0] * v4.m_v[0] - m_v[1] * v4.m_v[1] - m_v[2] * v4.m_v[2] -
           m_v[3] * v4.m_v[3];
}

inline EvtVector4C& EvtVector4C::operator*=( const EvtComplex& c )
{
    m_v[0] *= c;
    m_v[1] *= c;
    m_v[2] *= c;
    m_v[3] *= c;

    return *this;
}

inline EvtVector4C operator*( double d, const EvtVector4C& v2 )
{
    return EvtVector4C( v2.m_v[0] * d, v2.m_v[1] * d, v2.m_v[2] * d,
                        v2.m_v[3] * d );
}

inline EvtVector4C operator*( const EvtComplex& c, const EvtVector4C& v2 )
{
    return EvtVector4C( v2 ) *= c;
}

inline EvtVector4C operator*( const EvtVector4C& v2, const EvtComplex& c )
{
    return EvtVector4C( v2 ) *= c;
}

inline EvtVector4C operator*( const EvtComplex& c, const EvtVector4R& v2 )
{
    return EvtVector4C( c * v2.get( 0 ), c * v2.get( 1 ), c * v2.get( 2 ),
                        c * v2.get( 3 ) );
}

inline EvtVector4C::EvtVector4C( const EvtVector4R& v1 )
{
    m_v[0] = EvtComplex( v1.get( 0 ) );
    m_v[1] = EvtComplex( v1.get( 1 ) );
    m_v[2] = EvtComplex( v1.get( 2 ) );
    m_v[3] = EvtComplex( v1.get( 3 ) );
}

inline EvtComplex operator*( const EvtVector4R& v1, const EvtVector4C& v2 )
{
    return v1.get( 0 ) * v2.m_v[0] - v1.get( 1 ) * v2.m_v[1] -
           v1.get( 2 ) * v2.m_v[2] - v1.get( 3 ) * v2.m_v[3];
}

inline EvtComplex operator*( const EvtVector4C& v1, const EvtVector4R& v2 )
{
    return v1.m_v[0] * v2.get( 0 ) - v1.m_v[1] * v2.get( 1 ) -
           v1.m_v[2] * v2.get( 2 ) - v1.m_v[3] * v2.get( 3 );
}

inline EvtComplex operator*( const EvtVector4C& v1, const EvtVector4C& v2 )
{
    return v1.m_v[0] * v2.m_v[0] - v1.m_v[1] * v2.m_v[1] -
           v1.m_v[2] * v2.m_v[2] - v1.m_v[3] * v2.m_v[3];
}

inline EvtVector4C EvtVector4C::conj() const
{
    return EvtVector4C( ::conj( m_v[0] ), ::conj( m_v[1] ), ::conj( m_v[2] ),
                        ::conj( m_v[3] ) );
}

/// @}
#endif
