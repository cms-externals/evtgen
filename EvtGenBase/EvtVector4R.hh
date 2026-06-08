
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

#ifndef EVTVECTOR4R_HH
#define EVTVECTOR4R_HH

/// @addtogroup EvtGenBase
/// @{

#include <iosfwd>

class EvtVector3R;

/**
 * @class EvtVector4R
 * @brief Four-component real-valued Lorentz vector.
 *
 * @details Stores a 4-vector @f$(e, p_x, p_y, p_z)@f$ with @c double precision.
 * All Minkowski inner products use the **metric @f$(+,-,-,-)@f$**:
 * @f[
 *   v \cdot w \;=\; v_0 w_0 - v_1 w_1 - v_2 w_2 - v_3 w_3
 * @f]
 * implemented by both `cont()` and `operator*(v1, v2)`.
 *
 * Components are accessed by zero-based index:
 * 0 → energy/time, 1 → @f$p_x@f$, 2 → @f$p_y@f$, 3 → @f$p_z@f$.
 *
 * @note `dot(v2)` computes the **spatial 3-momentum dot product**
 * @f$p_x p_x' + p_y p_y' + p_z p_z'@f$, not the Minkowski product.
 * Use `operator*` or `cont()` for the Lorentz-invariant contraction.
 *
 * ### Free-function operators and utilities
 * | Expression | Result type | Meaning |
 * |---|---|---|
 * | `d * v`, `v * d` | EvtVector4R | real scalar multiplication |
 * | `v / d` | EvtVector4R | real scalar division |
 * | `v1 * v2` | double | Minkowski inner product |
 * | `v1 + v2`, `v1 - v2` | EvtVector4R | component-wise arithmetic |
 * | `rotateEuler(v, φ, θ, ψ)` | EvtVector4R | ZYZ rotation of spatial part (copy) |
 * | `boostTo(v, p4 [,inv])` | EvtVector4R | Lorentz boost to rest frame of @p p4 (copy) |
 * | `boostTo(v, β [,inv])` | EvtVector4R | Lorentz boost with velocity @p β (copy) |
 * | `s << v` | — | stream as `(e,px,py,pz)` |
 */
class EvtVector4R {
    /**
     * Real scalar multiplication: @f$ d \cdot \mathbf{v}_2 @f$.
     */
    inline friend EvtVector4R operator*( double d, const EvtVector4R& v2 );
    /**
     * Real scalar multiplication: @f$ \mathbf{v}_2 \cdot d @f$.
     */
    inline friend EvtVector4R operator*( const EvtVector4R& v2, double d );
    /**
     * Real scalar division: @f$ \mathbf{v}_2 / d @f$.
     */
    inline friend EvtVector4R operator/( const EvtVector4R& v2, double d );
    /**
     * Minkowski inner product: @f$ v_0 w_0 - v_1 w_1 - v_2 w_2 - v_3 w_3 @f$.
     */
    inline friend double operator*( const EvtVector4R& v1, const EvtVector4R& v2 );
    /**
     * Component-wise addition.
     */
    inline friend EvtVector4R operator+( const EvtVector4R& v1,
                                         const EvtVector4R& v2 );
    /**
     * Component-wise subtraction.
     */
    inline friend EvtVector4R operator-( const EvtVector4R& v1,
                                         const EvtVector4R& v2 );

  public:
    /**
     * Default constructor — initialises all four components to zero.
     */
    EvtVector4R();
    /**
     * Construct from four real components.
     *
     * @param e   Energy / time component (index 0).
     * @param px  x-momentum component (index 1).
     * @param py  y-momentum component (index 2).
     * @param pz  z-momentum component (index 3).
     */
    EvtVector4R( double e, double px, double py, double pz );

    /**
     * Set a single component by zero-based index.
     *
     * @param i  Component index: 0 = e, 1 = px, 2 = py, 3 = pz.
     * @param d  New value.
     */
    inline void set( int i, double d );
    /**
     * Set all four components at once.
     */
    inline void set( double e, double px, double py, double pz );

    /**
     * Scale this vector in-place: @f$ \mathbf{v} \mathrel{*}= c @f$.
     */
    inline EvtVector4R& operator*=( double c );
    /**
     * Divide this vector in-place: @f$ \mathbf{v} \mathrel{/}= c @f$.
     */
    inline EvtVector4R& operator/=( double c );
    /**
     * Add @p v2 to this vector in-place.
     */
    inline EvtVector4R& operator+=( const EvtVector4R& v2 );
    /**
     * Subtract @p v2 from this vector in-place.
     */
    inline EvtVector4R& operator-=( const EvtVector4R& v2 );

    /**
     * Return a single component by zero-based index.
     *
     * @param i  Component index: 0 = e, 1 = px, 2 = py, 3 = pz.
     */
    inline double get( int i ) const;

    /**
     * Minkowski contraction with @p v4.
     *
     * Returns @f$ v_0 w_0 - v_1 w_1 - v_2 w_2 - v_3 w_3 @f$.
     * Equivalent to `operator*(v1, v2)`.
     */
    inline double cont( const EvtVector4R& v4 ) const;

    /**
     * Stream the vector as `(e,px,py,pz)`.
     */
    friend std::ostream& operator<<( std::ostream& s, const EvtVector4R& v );

    /**
     * Lorentz invariant mass squared: @f$ m^2 = e^2 - p_x^2 - p_y^2 - p_z^2 @f$.
     *
     * May be negative for spacelike vectors.
     */
    double mass2() const;

    /**
     * Lorentz invariant mass @f$ m = \sqrt{m^2} @f$.
     *
     * Returns @f$\sqrt{m^2}@f$ if @f$ m^2 > 0 @f$, otherwise returns 0
     * (guards against spacelike or null vectors).
     */
    double mass() const;

    /**
     * Apply an in-place ZYZ Euler rotation to the spatial components.
     *
     * The energy component @f$v_0@f$ is left unchanged.
     * Uses the same ZYZ convention as EvtVector3R:
     * @f$ R = R_z(\phi)\, R_y(\theta)\, R_z(\psi) @f$.
     * @param alpha  First rotation angle around the z-axis (radians).
     * @param beta   Rotation angle around the (new) y-axis (radians).
     * @param gamma  Second rotation angle around the (new) z-axis (radians).
     */
    void applyRotateEuler( double alpha, double beta, double gamma );

    /**
     * Apply an in-place Lorentz boost to/from the rest frame of @p p4.
     *
     * The boost velocity is extracted as
     * @f$ \mathbf{\beta} = (p_x/e,\, p_y/e,\, p_z/e) @f$,
     * then delegates to `applyBoostTo(const EvtVector3R&, bool)`.
     * @param p4       4-momentum of the frame.
     * @param inverse  If @c true, apply the inverse boost (boost back).
     */
    void applyBoostTo( const EvtVector4R& p4, bool inverse = false );

    /**
     * Apply an in-place Lorentz boost with velocity @p boost.
     *
     * The boost is applied only when @f$ 0 < |\mathbf{\beta}|^2 < 1 @f$;
     * it is silently skipped otherwise (zero boost, superluminal, or
     * unphysical negative @f$|\mathbf{\beta}|^2@f$).
     * @param boost    3-velocity @f$ \mathbf{\beta} = \mathbf{v}/c @f$.
     * @param inverse  If @c true, negate the off-diagonal @f$\gamma\beta@f$
     * terms to apply the inverse boost.
     */
    void applyBoostTo( const EvtVector3R& boost, bool inverse = false );

    /**
     * Spatial cross product of the 3-momentum parts.
     *
     * Returns a 4-vector whose energy component is 0 and whose spatial part
     * is @f$ \vec{p} \times \vec{p}_2 @f$.
     */
    EvtVector4R cross( const EvtVector4R& v2 ) const;

    /**
     * Spatial 3-momentum dot product with @p v2.
     *
     * Returns @f$ p_x p_x' + p_y p_y' + p_z p_z' @f$.
     * @warning This is **not** the Minkowski inner product.
     * Use `operator*` or `cont()` for the Lorentz-invariant contraction.
     */
    double dot( const EvtVector4R& v2 ) const;

    /**
     * Spatial 3-momentum magnitude @f$ |\vec{p}| = \sqrt{p_x^2+p_y^2+p_z^2} @f$.
     */
    double d3mag() const;

    /**
     * Scalar triple product @f$(\vec{p}_1 \times \vec{p}_2)\cdot\vec{p}_3@f$
     *
     * evaluated in the rest frame of @c *this.
     * Computed via the 4D Levi-Civita tensor contraction:
     * @f$ -\frac{1}{m}\, \varepsilon^{\mu\nu\alpha\beta}\,
     * p_{0\mu}\, p_{1\nu}\, p_{2\alpha}\, p_{3\beta} @f$.
     * @pre `mass() > 0` — result is undefined (division by zero) for massless
     * or spacelike @c *this.
     * @param p1  First spatial 4-vector.
     * @param p2  Second spatial 4-vector.
     * @param p3  Third spatial 4-vector.
     */
    double scalartripler3( const EvtVector4R& p1, const EvtVector4R& p2,
                           const EvtVector4R& p3 ) const;

    /**
     * 3-momentum dot product of @p p1 and @p p2 in the rest frame of @c *this.
     *
     * Uses the Lorentz-invariant formula:
     * @f$ \frac{(p_0 \cdot p_1)(p_0 \cdot p_2)}{m^2} - p_1 \cdot p_2 @f$
     * where @f$\cdot@f$ denotes the Minkowski product.
     * @pre `mass2() != 0` — result is undefined (division by zero) for massless
     * or spacelike @c *this.
     * @param p1  First 4-vector.
     * @param p2  Second 4-vector.
     */
    double dotr3( const EvtVector4R& p1, const EvtVector4R& p2 ) const;

    /**
     * 3-momentum magnitude squared of @p p1 in the rest frame of @c *this.
     *
     * Uses the Lorentz-invariant formula:
     * @f$ \frac{(p_0 \cdot p_1)^2}{m^2} - p_1^2 @f$.
     * @pre `mass2() != 0` — result is undefined (division by zero) for massless
     * or spacelike @c *this.
     * @param p1  4-vector whose rest-frame magnitude squared is computed.
     */
    double mag2r3( const EvtVector4R& p1 ) const;

    /**
     * 3-momentum magnitude of @p p1 in the rest frame of @c *this.
     *
     * Returns @f$\sqrt{\texttt{mag2r3}(p_1)}@f$.
     * @pre `mag2r3(p1) >= 0` and `mass2() != 0`.
     * @param p1  4-vector whose rest-frame magnitude is computed.
     */
    double magr3( const EvtVector4R& p1 ) const;

  private:
    double m_v[4];    ///< Components: m_v[0]=e, m_v[1]=px, m_v[2]=py, m_v[3]=pz.

    /**
     * Convenience squaring helper.
     */
    inline double Square( double x ) const { return x * x; }
};

/**
 * Return a copy of @p rs rotated by ZYZ Euler angles.
 *
 * @see EvtVector4R::applyRotateEuler()
 */
EvtVector4R rotateEuler( const EvtVector4R& rs, double alpha, double beta,
                         double gamma );
/**
 * Return a copy of @p rs boosted to/from the rest frame of @p p4.
 *
 * @see EvtVector4R::applyBoostTo(const EvtVector4R&, bool)
 */
EvtVector4R boostTo( const EvtVector4R& rs, const EvtVector4R& p4,
                     bool inverse = false );
/**
 * Return a copy of @p rs boosted with velocity @p boost.
 *
 * @see EvtVector4R::applyBoostTo(const EvtVector3R&, bool)
 */
EvtVector4R boostTo( const EvtVector4R& rs, const EvtVector3R& boost,
                     bool inverse = false );

inline EvtVector4R& EvtVector4R::operator+=( const EvtVector4R& v2 )
{
    m_v[0] += v2.m_v[0];
    m_v[1] += v2.m_v[1];
    m_v[2] += v2.m_v[2];
    m_v[3] += v2.m_v[3];

    return *this;
}

inline EvtVector4R& EvtVector4R::operator-=( const EvtVector4R& v2 )
{
    m_v[0] -= v2.m_v[0];
    m_v[1] -= v2.m_v[1];
    m_v[2] -= v2.m_v[2];
    m_v[3] -= v2.m_v[3];

    return *this;
}

inline double EvtVector4R::mass2() const
{
    return m_v[0] * m_v[0] - m_v[1] * m_v[1] - m_v[2] * m_v[2] - m_v[3] * m_v[3];
}

inline EvtVector4R operator*( double c, const EvtVector4R& v2 )
{
    return EvtVector4R( v2 ) *= c;
}

inline EvtVector4R operator*( const EvtVector4R& v2, double c )
{
    return EvtVector4R( v2 ) *= c;
}

inline EvtVector4R operator/( const EvtVector4R& v2, double c )
{
    return EvtVector4R( v2 ) /= c;
}

inline EvtVector4R& EvtVector4R::operator*=( double c )
{
    m_v[0] *= c;
    m_v[1] *= c;
    m_v[2] *= c;
    m_v[3] *= c;

    return *this;
}

inline EvtVector4R& EvtVector4R::operator/=( double c )
{
    double cinv = 1.0 / c;
    m_v[0] *= cinv;
    m_v[1] *= cinv;
    m_v[2] *= cinv;
    m_v[3] *= cinv;

    return *this;
}

inline double operator*( const EvtVector4R& v1, const EvtVector4R& v2 )
{
    return v1.m_v[0] * v2.m_v[0] - v1.m_v[1] * v2.m_v[1] -
           v1.m_v[2] * v2.m_v[2] - v1.m_v[3] * v2.m_v[3];
}

inline double EvtVector4R::cont( const EvtVector4R& v4 ) const
{
    return m_v[0] * v4.m_v[0] - m_v[1] * v4.m_v[1] - m_v[2] * v4.m_v[2] -
           m_v[3] * v4.m_v[3];
}

inline EvtVector4R operator-( const EvtVector4R& v1, const EvtVector4R& v2 )
{
    return EvtVector4R( v1 ) -= v2;
}

inline EvtVector4R operator+( const EvtVector4R& v1, const EvtVector4R& v2 )
{
    return EvtVector4R( v1 ) += v2;
}

inline double EvtVector4R::get( int i ) const
{
    return m_v[i];
}

inline void EvtVector4R::set( int i, double d )
{
    m_v[i] = d;
}

inline void EvtVector4R::set( double e, double p1, double p2, double p3 )
{
    m_v[0] = e;
    m_v[1] = p1;
    m_v[2] = p2;
    m_v[3] = p3;
}

/// @}
#endif
