#include "iga/feibspline.h"
#include "iga/feinurbs.h"
#include "iga/iga.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "intarray.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <utility>
#include <vector>

using namespace oofem;
using Catch::Matchers::WithinAbs;

namespace {

// B-spline or NURBS interpolation without a Domain: the knot vectors (with the
// repeated knots) and the degrees are set directly, as postInitialize would.
template< class Base >
class TestPatch : public Base
{
public:
    TestPatch(const std::vector< int > &deg, const std::vector< FloatArray > &knots) : Base( ( int ) deg.size() )
    {
        for ( int i = 0; i < this->nsd; i++ ) {
            this->degree [ i ] = deg [ i ];
            this->knotVector [ i ] = knots [ i ];
            this->numberOfControlPoints [ i ] = knots [ i ].giveSize() - deg [ i ] - 1;
        }
    }
    void setWeights(const FloatArray &w) { this->weights = w; } // NURBS only
};

// Control points given directly instead of the nodes of an element; the knot span is optional.
class TestGeometry : public FEIIGAElementGeometryWrapper
{
    std::vector< Coordinates > points;
public:
    TestGeometry(std::vector< Coordinates > points, const IntArray *knotSpan = nullptr) :
        FEIIGAElementGeometryWrapper(nullptr, knotSpan), points( std::move(points) ) { }
    int giveNumberOfVertices() const override { return ( int ) points.size(); }
    const Coordinates giveVertexCoordinates(int i) const override { return points.at(i - 1); }
    const Element_Geometry_Type giveGeometryType() const override { return EGT_unknown; }
};

// The quadratic Bernstein polynomials (the B-spline basis on the knots 0 0 0 1 1 1)
double bernstein2(int i, double t) { return i == 0 ? ( 1. - t ) * ( 1. - t ) : i == 1 ? 2. * t * ( 1. - t ) : t * t; }
// and their derivatives
double dbernstein2(int i, double t) { return i == 0 ? -2. * ( 1. - t ) : i == 1 ? 2. - 4. * t : 2. * t; }

} // namespace

TEST_CASE( "tests/unit/iga_interpolation/bspline_end_of_knot_vector", "[IGA]" ) {
    // quadratic curve with the knot values 0 0.5 1: four control points, the last span ends at u = 1
    TestPatch< BSplineInterpolation > curve( { 2 }, { VecX({ 0., 0., 0., 0.5, 1., 1., 1. }) } );
    TestGeometry geo( { { 0., 0., 0. }, { 1., 0., 0. }, { 2., 0., 0. }, { 3., 0., 0. } } );
    IntArray lastSpan = { 3 };
    TestGeometry geoLastSpan( { { 0., 0., 0. }, { 1., 0., 0. }, { 2., 0., 0. }, { 3., 0., 0. } }, & lastSpan );

    // without a knot span, u = 1 belongs to the last span: the functions 2..4 are (0, 0, 1)
    FloatArray N, NLastSpan;
    curve.evalN(N, Vec1(1.0), geo);
    curve.evalN(NLastSpan, Vec1(1.0), geoLastSpan);
    IntArray mask;
    curve.giveKnotSpanBasisFuncMask(lastSpan, mask);
    REQUIRE( N.giveSize() == 3 );
    REQUIRE( mask.giveSize() == 3 );
    CHECK( ( mask.at(1) == 2 && mask.at(2) == 3 && mask.at(3) == 4 ) );
    FloatArray Nglobal(4);
    for ( int k = 1; k <= 3; k++ ) {
        CHECK_THAT( N.at(k), WithinAbs(NLastSpan.at(k), 1.e-14) );
        Nglobal.at( mask.at(k) ) = N.at(k);
    }
    CHECK_THAT( Nglobal.at(1), WithinAbs(0., 1.e-14) );
    CHECK_THAT( Nglobal.at(2), WithinAbs(0., 1.e-14) );
    CHECK_THAT( Nglobal.at(3), WithinAbs(0., 1.e-14) );
    CHECK_THAT( Nglobal.at(4), WithinAbs(1., 1.e-14) );

    // the end of the curve is the last control point
    Coordinates x;
    curve.local2global(x, Vec1(1.0), geo);
    CHECK_THAT( x [ 0 ], WithinAbs(3., 1.e-14) );
}

TEST_CASE( "tests/unit/iga_interpolation/bspline_parameter_outside_knot_vector", "[IGA]" ) {
    TestPatch< BSplineInterpolation > curve( { 2 }, { VecX({ 0., 0., 0., 0.5, 1., 1., 1. }) } );
    TestGeometry geo( { { 0., 0., 0. }, { 1., 0., 0. }, { 2., 0., 0. }, { 3., 0., 0. } } );
    FloatArray N;
    REQUIRE_THROWS( curve.evalN(N, Vec1(1.5), geo) );
    REQUIRE_THROWS( curve.evalN(N, Vec1(-0.5), geo) );
    REQUIRE_THROWS( curve.evalN(N, Vec1( std::nan("") ), geo) );
}

TEST_CASE( "tests/unit/iga_interpolation/bspline_trilinear_cube", "[IGA]" ) {
    // trilinear patch of the unit cube, control points numbered with u fastest: x = u, y = v, z = t
    FloatArray U = VecX({ 0., 0., 1., 1. });
    TestPatch< BSplineInterpolation > cube( { 1, 1, 1 }, { U, U, U } );
    std::vector< Coordinates > points;
    for ( int k = 0; k < 2; k++ ) {
        for ( int j = 0; j < 2; j++ ) {
            for ( int i = 0; i < 2; i++ ) {
                points.push_back( { double( i ), double( j ), double( k ) } );
            }
        }
    }
    TestGeometry geo(points);

    FloatArray xi = Vec3(0.3, 0.6, 0.2);
    FloatMatrix dNdx;
    double J = cube.evaldNdx(dNdx, xi, geo);
    CHECK_THAT( J, WithinAbs(1., 1.e-14) );
    REQUIRE( dNdx.giveNumberOfRows() == 8 );
    // N = Nu(u) Nv(v) Nt(t) with the linear functions (1 - s, s); on the unit cube dN/dx = dN/du etc.
    int c = 1;
    for ( int k = 0; k < 2; k++ ) {
        for ( int j = 0; j < 2; j++ ) {
            for ( int i = 0; i < 2; i++, c++ ) {
                double nu = i ? xi [ 0 ] : 1. - xi [ 0 ], nv = j ? xi [ 1 ] : 1. - xi [ 1 ], nt = k ? xi [ 2 ] : 1. - xi [ 2 ];
                double du = i ? 1. : -1., dv = j ? 1. : -1., dt = k ? 1. : -1.;
                CHECK_THAT( dNdx.at(c, 1), WithinAbs(du * nv * nt, 1.e-14) );
                CHECK_THAT( dNdx.at(c, 2), WithinAbs(nu * dv * nt, 1.e-14) );
                CHECK_THAT( dNdx.at(c, 3), WithinAbs(nu * nv * dt, 1.e-14) );
            }
        }
    }
}

TEST_CASE( "tests/unit/iga_interpolation/nurbs_basis_with_weights", "[IGA]" ) {
    // quadratic x linear patch with one knot span and non-unit weights
    TestPatch< NURBSInterpolation > patch( { 2, 1 }, { VecX({ 0., 0., 0., 1., 1., 1. }), VecX({ 0., 0., 1., 1. }) } );
    FloatArray w = Vec6(1.0, 0.7, 1.3, 0.9, 1.6, 1.1);
    patch.setWeights(w);
    IntArray span = { 2, 1 };
    TestGeometry geo( { { 0., 0., 0. }, { 1., 0., 0. }, { 2., 0., 0. }, { 0., 1., 0. }, { 1., 1., 0. }, { 2., 1., 0. } }, & span );

    double u = 0.3, v = 0.6;
    FloatArray N;
    patch.evalN(N, Vec2(u, v), geo);
    REQUIRE( N.giveSize() == 6 );
    // R_i = w_i B_i / sum_k(w_k B_k), B = Bu(u) Bv(v), u index fastest
    double Bv [ 2 ] = { 1. - v, v };
    double sum = 0.;
    for ( int k = 0; k < 6; k++ ) {
        sum += w [ k ] * bernstein2(k % 3, u) * Bv [ k / 3 ];
    }
    for ( int k = 0; k < 6; k++ ) {
        CHECK_THAT( N [ k ], WithinAbs(w [ k ] * bernstein2(k % 3, u) * Bv [ k / 3 ] / sum, 1.e-14) );
    }
    CHECK_THAT( N.sum(), WithinAbs(1., 1.e-14) );
}

TEST_CASE( "tests/unit/iga_interpolation/nurbs_curve_derivatives", "[IGA]" ) {
    // quadratic curve with the control points x = 0, 1, 2
    TestPatch< NURBSInterpolation > curve( { 2 }, { VecX({ 0., 0., 0., 1., 1., 1. }) } );
    TestGeometry geo( { { 0., 0., 0. }, { 1., 0., 0. }, { 2., 0., 0. } } );
    double xi = 0.3;

    // unit weights: x = 2 xi, so dN/dx = dN/dxi / 2
    curve.setWeights( Vec3(1., 1., 1.) );
    FloatMatrix dNdx;
    double J = curve.evaldNdx(dNdx, Vec1(xi), geo);
    CHECK_THAT( J, WithinAbs(2., 1.e-14) );
    for ( int k = 0; k < 3; k++ ) {
        CHECK_THAT( dNdx(k, 0), WithinAbs(dbernstein2(k, xi) / 2., 1.e-14) );
    }

    // non-unit weights: dR/dx = (dR/dxi) / (dx/dxi) with R = w B / W, W = sum(w B)
    FloatArray w = Vec3(1., 2., 1.);
    curve.setWeights(w);
    double W = 0., dW = 0., dx = 0., dR [ 3 ];
    for ( int k = 0; k < 3; k++ ) {
        W += w [ k ] * bernstein2(k, xi);
        dW += w [ k ] * dbernstein2(k, xi);
    }
    for ( int k = 0; k < 3; k++ ) {
        dR [ k ] = w [ k ] * ( dbernstein2(k, xi) * W - bernstein2(k, xi) * dW ) / ( W * W );
        dx += dR [ k ] * k; // x_k = k
    }
    J = curve.evaldNdx(dNdx, Vec1(xi), geo);
    CHECK_THAT( J, WithinAbs(dx, 1.e-14) );
    for ( int k = 0; k < 3; k++ ) {
        CHECK_THAT( dNdx(k, 0), WithinAbs(dR [ k ] / dx, 1.e-14) );
    }
}
