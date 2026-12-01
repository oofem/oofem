#include "sm/Materials/ConcreteMaterials/concretedpm2.h"
#include "sm/Materials/isolinearelasticmaterial.h"
#include "material.h"
#include "dynamicinputrecord.h"
#include "floatarrayf.h"
#include <catch2/catch_test_macros.hpp>
#include <array>
#include <cmath>
#include <memory>
#include <utility>
#include <vector>

using namespace oofem;

namespace {

// Constructs a ConcreteDPM2 with plausible concrete parameters. No Domain is
// needed: none of the plane-stress invariant/derivative helpers under test
// touch the domain, and FEMComponent's constructor only stores the pointer.
std::unique_ptr<ConcreteDPM2>
makeConcreteDPM2(int damFlag = -1)
{
    auto ir = std::make_shared<DynamicInputRecord>();
    ir->setField(2400.e-9, _IFT_Material_density);
    ir->setField(30000., _IFT_IsotropicLinearElasticMaterial_e);
    ir->setField(0.2, _IFT_IsotropicLinearElasticMaterial_n);
    ir->setField(0., _IFT_IsotropicLinearElasticMaterial_talpha);
    ir->setField(30., _IFT_ConcreteDPM2_fc);
    ir->setField(3., _IFT_ConcreteDPM2_ft);
    ir->setField(5.e-5, _IFT_ConcreteDPM2_wf);
    if ( damFlag >= 0 ) {
        ir->setField(damFlag, _IFT_ConcreteDPM2_damflag);
    }

    auto mat = std::make_unique<ConcreteDPM2>(1, nullptr);
    mat->initializeFrom(ir);
    return mat;
}

bool
closeEnough(double a, double b, double relTol = 1.e-3, double absTol = 1.e-6)
{
    return std::abs(a - b) <= absTol + relTol * std::max(std::abs(a), std::abs(b));
}

} // namespace

TEST_CASE( "tests/unit/concretedpm2_planestress", "[ConcreteDPM2]" ) {
    auto mat = makeConcreteDPM2();

    const double h = 1.e-3; // MPa, principal-stress perturbation for stress-direction FDs
    const double hk = 1.e-4; // perturbation for kappa-direction FDs

    // Generic (non-symmetric) states, chosen to stay away from the Lode angle
    // boundaries theta = 0 (uniaxial tension / equibiaxial compression) and
    // theta = pi/3 (uniaxial compression / equibiaxial tension), where the
    // derivatives of k are documented as non-unique.
    std::vector< std::pair< double, double > > genericStates = {
        { -5.0, 2.0 }, { 1.0, -7.0 }, { 4.0, 1.5 }, { -3.0, -8.0 }
    };

    // Boundary / symmetric states. Only used to check quantities that are
    // proven smooth there (the yield function f and the invariants themselves);
    // see algoCDPM.tex, "Non-uniqueness of the Jacobi matrix".
    std::vector< std::pair< double, double > > boundaryStates = {
        { 3.0, 0.0 },      // uniaxial tension,        theta = 0
        { 0.0, -3.0 },     // uniaxial compression,    theta = pi/3
        { 2.0, 2.0 },      // equibiaxial tension,     theta = pi/3
        { -10.0, -10.0 }   // equibiaxial compression, theta = 0
    };

    std::vector< double > kappas = { 0.0, 0.3, 0.6, 1.0, 1.4 };
    // Kappa values used only when kappa itself is the finite-difference
    // direction: avoid landing exactly on the hardening-law kinks at kappa = 0
    // (computeHardeningOne is constant for kappa <= 0, cubic for 0 < kappa < 1)
    // and kappa = 1 (see algoCDPM.tex / computeHardeningOnePrime).
    std::vector< double > kappasForKappaFD = { 0.3, 0.6, 0.8, 1.4, 2.0 };

    SECTION( "computeInvariants_PlaneStress is internally consistent" ) {
        auto allStates = genericStates;
        allStates.insert(allStates.end(), boundaryStates.begin(), boundaryStates.end() );
        for ( auto &st : allStates ) {
            auto inv = mat->computeInvariants_PlaneStress(st.first, st.second);
            CHECK( inv.rho >= 0. );
            CHECK( closeEnough(inv.sig, ( st.first + st.second ) / 3., 1.e-9, 1.e-9) );
            CHECK( inv.theta >= -1.e-9 );
            CHECK( inv.theta <= M_PI / 3. + 1.e-9 );
            CHECK( std::isfinite(inv.dRho[0]) );
            CHECK( std::isfinite(inv.dRho[1]) );
            CHECK( std::isfinite(inv.dTheta[0]) );
            CHECK( std::isfinite(inv.dTheta[1]) );
        }
    }

    SECTION( "Lode angle derivative uses the sgn(0) = 0 convention at degenerate states" ) {
        // The hand-off note reports that sgn(0) = +-1 fails to converge for an
        // equibiaxial-tension trial state; sgn(0) = 0 is used instead. Check
        // that the degenerate cases (s1 = s2, or one of them exactly zero)
        // produce finite, vanishing one-sided-average derivatives rather than
        // propagating a +-1 sign jump.
        for ( double s : { 3.0, -5.0, 10.0 } ) {
            auto inv = mat->computeInvariants_PlaneStress(s, s);
            CHECK( std::isfinite(inv.dTheta[0]) );
            CHECK( std::isfinite(inv.dTheta[1]) );
            CHECK( std::abs(inv.dTheta[0]) < 1.e-9 );
            CHECK( std::abs(inv.dTheta[1]) < 1.e-9 );
        }
        auto inv = mat->computeInvariants_PlaneStress(0.0, -4.0);
        CHECK( std::isfinite(inv.dTheta[0]) );
        CHECK( std::isfinite(inv.dTheta[1]) );
    }

    SECTION( "f1, f2 match finite differences of the yield function, including at Lode angle boundaries" ) {
        auto F = [&](double kappa, double s1, double s2) {
                     auto i = mat->computeInvariants_PlaneStress(s1, s2);
                     return mat->computeYieldValue(i.sig, i.rho, i.theta, kappa);
                 };

        auto allStates = genericStates;
        allStates.insert(allStates.end(), boundaryStates.begin(), boundaryStates.end() );

        for ( double kappa : kappas ) {
            for ( auto &st : allStates ) {
                double s1 = st.first, s2 = st.second;
                auto inv = mat->computeInvariants_PlaneStress(s1, s2);
                auto f = mat->computeDFDPrincipal_PlaneStress(inv, kappa);

                double df1 = ( F(kappa, s1 + h, s2) - F(kappa, s1 - h, s2) ) / ( 2. * h );
                double df2 = ( F(kappa, s1, s2 + h) - F(kappa, s1, s2 - h) ) / ( 2. * h );

                CHECK( closeEnough(f[0], df1) );
                CHECK( closeEnough(f[1], df2) );
            }
        }
    }

    SECTION( "k1, k2 match finite differences of k = dKappa/dDeltaLambda, away from Lode angle boundaries" ) {
        auto K = [&](double kappa, double s1, double s2) {
                     auto i = mat->computeInvariants_PlaneStress(s1, s2);
                     return mat->computeDKappaDDeltaLambda(i.sig, i.rho, i.theta, kappa);
                 };

        for ( double kappa : kappas ) {
            for ( auto &st : genericStates ) {
                double s1 = st.first, s2 = st.second;
                auto inv = mat->computeInvariants_PlaneStress(s1, s2);
                auto k = mat->computeDKDPrincipal_PlaneStress(inv, kappa);

                double dk1 = ( K(kappa, s1 + h, s2) - K(kappa, s1 - h, s2) ) / ( 2. * h );
                double dk2 = ( K(kappa, s1, s2 + h) - K(kappa, s1, s2 - h) ) / ( 2. * h );

                CHECK( closeEnough(k[0], dk1) );
                CHECK( closeEnough(k[1], dk2) );
            }
        }
    }

    SECTION( "G_ij matches finite differences of g1, g2 (plastic potential has no Lode angle dependence)" ) {
        auto g1fun = [&](double kappa, double s1, double s2) {
                         auto i = mat->computeInvariants_PlaneStress(s1, s2);
                         return mat->computeDGDPrincipal_PlaneStress(i, kappa)[0];
                     };
        auto g2fun = [&](double kappa, double s1, double s2) {
                         auto i = mat->computeInvariants_PlaneStress(s1, s2);
                         return mat->computeDGDPrincipal_PlaneStress(i, kappa)[1];
                     };

        auto allStates = genericStates;
        allStates.insert(allStates.end(), boundaryStates.begin(), boundaryStates.end() );

        for ( double kappa : kappas ) {
            for ( auto &st : allStates ) {
                double s1 = st.first, s2 = st.second;
                auto inv = mat->computeInvariants_PlaneStress(s1, s2);
                auto G = mat->computeDDGDDPrincipal_PlaneStress(inv, kappa);

                double G11 = ( g1fun(kappa, s1 + h, s2) - g1fun(kappa, s1 - h, s2) ) / ( 2. * h );
                double G12 = ( g1fun(kappa, s1, s2 + h) - g1fun(kappa, s1, s2 - h) ) / ( 2. * h );
                double G21 = ( g2fun(kappa, s1 + h, s2) - g2fun(kappa, s1 - h, s2) ) / ( 2. * h );
                double G22 = ( g2fun(kappa, s1, s2 + h) - g2fun(kappa, s1, s2 - h) ) / ( 2. * h );

                CHECK( closeEnough(G.at(1, 1), G11) );
                CHECK( closeEnough(G.at(1, 2), G12) );
                CHECK( closeEnough(G.at(2, 1), G21) );
                CHECK( closeEnough(G.at(2, 2), G22) );
            }
        }
    }

    SECTION( "G_i-kappa matches finite differences of g1, g2 with respect to kappa" ) {
        for ( double kappa : kappasForKappaFD ) {
            for ( auto &st : genericStates ) {
                auto inv = mat->computeInvariants_PlaneStress(st.first, st.second);
                auto Gk = mat->computeDDGDPrincipalDKappa_PlaneStress(inv, kappa);

                auto gPlus = mat->computeDGDPrincipal_PlaneStress(inv, kappa + hk);
                auto gMinus = mat->computeDGDPrincipal_PlaneStress(inv, kappa - hk);

                double dG1k = ( gPlus[0] - gMinus[0] ) / ( 2. * hk );
                double dG2k = ( gPlus[1] - gMinus[1] ) / ( 2. * hk );

                CHECK( closeEnough(Gk[0], dG1k, 1.e-2) );
                CHECK( closeEnough(Gk[1], dG2k, 1.e-2) );
            }
        }
    }

    SECTION( "computeDFDKappa_NoCutoff matches finite difference of the yield function with respect to kappa" ) {
        for ( double kappa : kappasForKappaFD ) {
            for ( auto &st : genericStates ) {
                auto inv = mat->computeInvariants_PlaneStress(st.first, st.second);
                double fk = mat->computeDFDKappa_NoCutoff(inv.sig, inv.rho, inv.theta, kappa);

                double fPlus = mat->computeYieldValue(inv.sig, inv.rho, inv.theta, kappa + hk);
                double fMinus = mat->computeYieldValue(inv.sig, inv.rho, inv.theta, kappa - hk);
                double dfk = ( fPlus - fMinus ) / ( 2. * hk );

                CHECK( closeEnough(fk, dfk, 1.e-2) );
            }
        }
    }

    SECTION( "Principal stress <-> global transform is a round trip" ) {
        std::vector< FloatArrayF< 3 > > cartesian = {
            { 3., 0., 0. }, { 0., -3., 0. }, { 1., -7., 2.5 },
            { -5., 2., -1.2 }, { 2., 2., 0. }, { -10., -10., 0. }
        };
        for ( auto &s : cartesian ) {
            double s1, s2, c, sn;
            mat->computePrincipalStress_PlaneStress(s, s1, s2, c, sn);
            CHECK( s1 >= s2 );
            auto back = mat->transformPrincipalToGlobal_PlaneStress(s1, s2, c, sn);
            CHECK( closeEnough(back[0], s[0], 1.e-9, 1.e-9) );
            CHECK( closeEnough(back[1], s[1], 1.e-9, 1.e-9) );
            CHECK( closeEnough(back[2], s[2], 1.e-9, 1.e-9) );
        }
    }

    SECTION( "performRegularReturn_PlaneStress converges to an admissible point on the yield surface" ) {
        // Integration-level check of the actual 4x4 Newton solve (not just its
        // building blocks): for a trial state outside the yield surface, the
        // regular return must converge, land (approximately) on f = 0, and
        // produce a non-negative plastic multiplier (admissibility, see
        // "Admissibility of the solution" in algoCDPM.tex).
        //
        // The trial excursions below are deliberately modest (a realistic
        // single load increment, not an arbitrarily large jump): with the
        // default AHard/BHard/CHard/DHard, x_h(sigV) -> 0 in tension, so
        // k = dKappa/dDeltaLambda becomes very large there and the basin of
        // convergence of a single, undamped Newton solve shrinks accordingly.
        // Recovering from larger jumps is the job of the strain-subdivision
        // loop in performPlasticityReturn_PlaneStress (not tested here, since
        // it requires a GaussPoint/status), consistent with "Admissibility of
        // the solution" in algoCDPM.tex, which prescribes damping or strain
        // subdivision as the fallback for exactly this situation.
        std::vector< std::pair< double, double > > trialStates = {
            { 3.05, 0.0 },     // uniaxial tension, just past ft = 3
            { 0.0, -32.0 },    // uniaxial compression, just past fc = 30
            { -32.0, -32.0 },  // equibiaxial compression, just past fc
            { 2.7, 2.7 }       // equibiaxial tension, just past its (lower) threshold
        };

        for ( auto &st : trialStates ) {
            double s1 = st.first, s2 = st.second;
            double deltaLambda = -1.;
            ConcreteDPM2::ConcreteDPM2_ReturnResult result = ConcreteDPM2::RR_Unknown;

            double kappa = mat->performRegularReturn_PlaneStress(s1, s2, deltaLambda, result, 0.0);

            CHECK( result == ConcreteDPM2::RR_Converged );
            CHECK( deltaLambda >= 0. );
            CHECK( kappa >= 0. );

            auto inv = mat->computeInvariants_PlaneStress(s1, s2);
            double residual = mat->computeYieldValue(inv.sig, inv.rho, inv.theta, kappa);
            CHECK( std::abs(residual) < 1.e-4 );
        }
    }

    SECTION( "Single-return linearization matches finite differences of the return map" ) {
        // computeLinearization_PlaneStress delivers the sensitivities of the
        // converged return to the trial state,
        //   delta sigma = T delta sigmaTr + t delta kappaTr
        //   delta kappa = n . delta sigmaTr + mu delta kappaTr
        // (algoCDPM.tex, "Algorithmic stiffness matrix for plane stress");
        // the algorithmic stiffness of an unsubdivided step is T De. Check all
        // four blocks against central finite differences of the full return
        // map (principal decomposition -> 4x4 Newton solve -> rotation back).
        //
        // The default material has hp = 0.5, so the trial value of kappa
        // genuinely influences the result and t, mu are nontrivial. The trial
        // states avoid the Lode-angle boundaries (theta = pi/3), where the
        // return map is documented as non-differentiable, and are modest
        // excursions for the same reason as in the regular-return section.
        auto returnMap = [&](const FloatArrayF< 3 > &sigTr, double kappa0,
                             double &s1, double &s2, double &dl) {
                             double c, sn;
                             mat->computePrincipalStress_PlaneStress(sigTr, s1, s2, c, sn);
                             ConcreteDPM2::ConcreteDPM2_ReturnResult rr = ConcreteDPM2::RR_Unknown;
                             dl = 0.;
                             double kap = mat->performRegularReturn_PlaneStress(s1, s2, dl, rr, kappa0);
                             REQUIRE( rr == ConcreteDPM2::RR_Converged );
                             return std::make_pair(mat->transformPrincipalToGlobal_PlaneStress(s1, s2, c, sn), kap);
                         };

        struct TrialCase {
            FloatArrayF< 3 >sigTr;
            double kappa0;
        };
        std::vector< TrialCase > cases = {
            { { 1.0, -34.0, 2.0 }, 0.0 },    // compression dominated, mixed with shear
            { { -33.0, -30.0, 1.5 }, 0.3 },  // biaxial compression, first hardening stage
            { { 0.5, -33.0, 1.0 }, 1.05 },   // second hardening stage (hp active, qh2 > 1)
            { { 3.3, 0.5, 0.4 }, 0.0 }       // tension dominated
        };

        const double hs = 1.e-4;  // MPa, trial-stress perturbation
        const double hk0 = 1.e-6; // trial-kappa perturbation

        for ( auto &tc : cases ) {
            CAPTURE( tc.sigTr[0], tc.sigTr[1], tc.sigTr[2], tc.kappa0 );
            double s1, s2, dl;
            auto base = returnMap(tc.sigTr, tc.kappa0, s1, s2, dl);
            auto lin = mat->computeLinearization_PlaneStress(tc.sigTr, s1, s2, base.second, dl);

            for ( int j = 0; j < 3; j++ ) {
                auto sigPlus = tc.sigTr;
                auto sigMinus = tc.sigTr;
                sigPlus[j] += hs;
                sigMinus[j] -= hs;
                double p1, p2, pdl;
                auto plus = returnMap(sigPlus, tc.kappa0, p1, p2, pdl);
                auto minus = returnMap(sigMinus, tc.kappa0, p1, p2, pdl);

                for ( int i = 0; i < 3; i++ ) {
                    double fd = ( plus.first[i] - minus.first[i] ) / ( 2. * hs );
                    CHECK( closeEnough(lin.T.at(i + 1, j + 1), fd, 1.e-3, 1.e-5) );
                }
                double fdKappa = ( plus.second - minus.second ) / ( 2. * hs );
                CHECK( closeEnough(lin.n[j], fdKappa, 1.e-3, 1.e-6) );
            }

            double p1, p2, pdl;
            auto kPlus = returnMap(tc.sigTr, tc.kappa0 + hk0, p1, p2, pdl);
            auto kMinus = returnMap(tc.sigTr, tc.kappa0 - hk0, p1, p2, pdl);
            for ( int i = 0; i < 3; i++ ) {
                double fd = ( kPlus.first[i] - kMinus.first[i] ) / ( 2. * hk0 );
                CHECK( closeEnough(lin.t[i], fd, 1.e-3, 1.e-4) );
            }
            double fdMu = ( kPlus.second - kMinus.second ) / ( 2. * hk0 );
            CHECK( closeEnough(lin.mu, fdMu, 1.e-3, 1.e-6) );
        }
    }

    SECTION( "g3 out-of-plane chain rule factors match finite differences of the full 3D invariants" ) {
        // g3 = (1/3) dg/dsigV - (s1+s2)/(3 rho) dg/drho is derived from the full
        // 3D invariants differentiated w.r.t. sigma_3 and evaluated at sigma_3 = 0
        // (not from the sigma_3 = 0 reduced rho/theta formulas used elsewhere).
        // Check the two chain-rule factors directly against finite differences
        // of the general 3D sig(s1,s2,s3), rho(s1,s2,s3).
        double hz = 1.e-3;
        auto allStates = genericStates;
        allStates.insert(allStates.end(), boundaryStates.begin(), boundaryStates.end() );

        for ( auto &st : allStates ) {
            double s1 = st.first, s2 = st.second;

            auto sigRho = [&](double s3) {
                             double sig = ( s1 + s2 + s3 ) / 3.;
                             double rho = std::sqrt( ( 1. / 3. ) * ( ( s1 - s2 ) * ( s1 - s2 ) +
                                                                     ( s2 - s3 ) * ( s2 - s3 ) +
                                                                     ( s3 - s1 ) * ( s3 - s1 ) ) );
                             return std::make_pair(sig, rho);
                         };

            auto plus = sigRho(hz);
            auto minus = sigRho(-hz);
            auto zero = sigRho(0.);

            double dSigDSig3 = ( plus.first - minus.first ) / ( 2. * hz );
            CHECK( closeEnough(dSigDSig3, 1. / 3., 1.e-9, 1.e-9) );

            if ( zero.second > 1.e-6 ) {
                double dRhoDSig3 = ( plus.second - minus.second ) / ( 2. * hz );
                CHECK( closeEnough(dRhoDSig3, -( s1 + s2 ) / ( 3. * zero.second ) ) );
            }
        }
    }

    SECTION( "P_omega matches finite differences of the damage reduction, for damflag 0, 1 and 3" ) {
        // Stress states deliberately away from sigma_1 = sigma_2 and from a
        // vanishing principal stress: the split assigns a principal stress to
        // tension or to compression by its sign, so the derivative jumps there
        // (see the hand-off note, remarks on non-smooth states).
        std::vector< FloatArrayF< 3 > > states = {
            { 4.0, 1.5, 0.8 },      // both principal stresses positive
            { -5.0, -9.0, 1.2 },    // both negative
            { 3.0, -6.0, 1.5 },     // mixed signs
            { -2.0, 7.0, -2.5 },    // mixed signs, negative shear
            { 6.0, 2.0, 0.0 },      // no shear, principal axes aligned with x, y
            { 1.0, -4.0, 3.0 }      // mixed signs, strong shear
        };
        std::vector< std::pair< double, double > > damages = {
            { 0.0, 0.0 }, { 0.35, 0.0 }, { 0.0, 0.45 }, { 0.6, 0.25 }, { 0.9, 0.8 }
        };

        const double hs = 1.e-5; // MPa

        for ( int damFlag : { 0, 1, 3 } ) {
            auto m = makeConcreteDPM2(damFlag);
            for ( auto &s : states ) {
                for ( auto &w : damages ) {
                    auto P = m->computeDNominalDEffective_PlaneStress(s, w.first, w.second);
                    for ( int j = 1; j <= 3; j++ ) {
                        auto sp = s, sm = s;
                        sp.at(j) += hs;
                        sm.at(j) -= hs;
                        auto np = m->computeNominalStress_PlaneStress(sp, w.first, w.second);
                        auto nm = m->computeNominalStress_PlaneStress(sm, w.first, w.second);
                        for ( int i = 1; i <= 3; i++ ) {
                            double fd = ( np.at(i) - nm.at(i) ) / ( 2. * hs );
                            CHECK( closeEnough(fd, P.at(i, j), 1.e-4, 1.e-7) );
                        }
                    }
                }
            }
        }
    }

    SECTION( "P_omega reduces to a multiple of the unit matrix where it must" ) {
        // damflag 0: no damage reduction at all.
        auto m0 = makeConcreteDPM2(0);
        auto P0 = m0->computeDNominalDEffective_PlaneStress({ 3.0, -6.0, 1.5 }, 0.7, 0.4);
        for ( int i = 1; i <= 3; i++ ) {
            for ( int j = 1; j <= 3; j++ ) {
                CHECK( closeEnough(P0.at(i, j), i == j ? 1. : 0.) );
            }
        }

        // damflag 3: the isotropic tensile reduction, whatever the stress state.
        auto m3 = makeConcreteDPM2(3);
        auto P3 = m3->computeDNominalDEffective_PlaneStress({ 3.0, -6.0, 1.5 }, 0.7, 0.4);
        for ( int i = 1; i <= 3; i++ ) {
            for ( int j = 1; j <= 3; j++ ) {
                CHECK( closeEnough(P3.at(i, j), i == j ? 0.3 : 0.) );
            }
        }

        // damflag 1 with both principal stresses of the same sign: only one
        // damage variable is active, so P_omega = (1 - omega) I.
        auto m1 = makeConcreteDPM2(1);
        auto Pt = m1->computeDNominalDEffective_PlaneStress({ 4.0, 1.5, 0.8 }, 0.65, 0.2);
        auto Pc = m1->computeDNominalDEffective_PlaneStress({ -5.0, -9.0, 1.2 }, 0.65, 0.2);
        for ( int i = 1; i <= 3; i++ ) {
            for ( int j = 1; j <= 3; j++ ) {
                CHECK( closeEnough(Pt.at(i, j), i == j ? 0.35 : 0.) );
                CHECK( closeEnough(Pc.at(i, j), i == j ? 0.8 : 0.) );
            }
        }

        // Equal principal stresses: the rotation factor is 0/0 and must fall
        // back to the common damage factor, again giving (1 - omega) I.
        auto Pe = m1->computeDNominalDEffective_PlaneStress({ 5.0, 5.0, 0.0 }, 0.65, 0.2);
        for ( int i = 1; i <= 3; i++ ) {
            for ( int j = 1; j <= 3; j++ ) {
                CHECK( closeEnough(Pe.at(i, j), i == j ? 0.35 : 0.) );
            }
        }
    }

    SECTION( "Auxiliary damage derivatives match finite differences of their own functions" ) {
        // Building blocks of the damage growth terms. Each is checked against a
        // central difference of the quantity it differentiates, taken in the
        // principal stress plane. States stay away from rho = 0, from a
        // vanishing principal stress and from sigma_V = 0, where the split, the
        // Lode angle or the ductility measure is not smooth.
        std::vector< std::pair< double, double > > sts = {
            { 4.0, 1.5 }, { -5.0, -9.0 }, { 3.0, -6.0 }, { -2.0, -7.0 },
            { 6.0, 2.5 }, { 1.0, -4.0 }, { -8.0, -3.0 }
        };
        std::vector< double > kappas = { 0.3, 0.8, 1.4, 2.0 };
        const double h = 1.e-6;

        for ( auto &st : sts ) {
            auto inv = mat->computeInvariants_PlaneStress(st.first, st.second);

            // Equivalent strain: a function of the stress only.
            auto dEps = mat->computeDEquivStrainDZ_PlaneStress(inv);
            for ( int j = 0; j < 2; j++ ) {
                double a = st.first + ( j == 0 ? h : 0. ), b = st.second + ( j == 1 ? h : 0. );
                double c = st.first - ( j == 0 ? h : 0. ), d = st.second - ( j == 1 ? h : 0. );
                auto ip = mat->computeInvariants_PlaneStress(a, b);
                auto im = mat->computeInvariants_PlaneStress(c, d);
                double fd = ( mat->computeEquivalentStrain(ip.sig, ip.rho, ip.theta)
                              - mat->computeEquivalentStrain(im.sig, im.rho, im.theta) ) / ( 2. * h );
                CHECK( closeEnough(fd, dEps[j], 1.e-4, 1.e-12) );
            }
            CHECK( dEps[2] == 0. );
            CHECK( dEps[3] == 0. );

            // Ductility measure of the damage part.
            auto dXs = mat->computeDDuctilityDamageDZ_PlaneStress(inv);
            for ( int j = 0; j < 2; j++ ) {
                double a = st.first + ( j == 0 ? h : 0. ), b = st.second + ( j == 1 ? h : 0. );
                double c = st.first - ( j == 0 ? h : 0. ), d = st.second - ( j == 1 ? h : 0. );
                auto ip = mat->computeInvariants_PlaneStress(a, b);
                auto im = mat->computeInvariants_PlaneStress(c, d);
                double fd = ( mat->computeDuctilityMeasureDamage(nullptr, ip.sig, ip.rho)
                              - mat->computeDuctilityMeasureDamage(nullptr, im.sig, im.rho) ) / ( 2. * h );
                CHECK( closeEnough(fd, dXs[j], 1.e-4, 1.e-10) );
            }

            for ( double kappa : kappas ) {
                // beta_c, proportional to qh2/rho.
                auto dBeta = mat->computeDBetaCDZ_PlaneStress(inv, kappa);
                for ( int j = 0; j < 2; j++ ) {
                    double a = st.first + ( j == 0 ? h : 0. ), b = st.second + ( j == 1 ? h : 0. );
                    double c = st.first - ( j == 0 ? h : 0. ), d = st.second - ( j == 1 ? h : 0. );
                    double fd = ( mat->computeBetaC_PlaneStress(mat->computeInvariants_PlaneStress(a, b), kappa)
                                  - mat->computeBetaC_PlaneStress(mat->computeInvariants_PlaneStress(c, d), kappa) ) / ( 2. * h );
                    CHECK( closeEnough(fd, dBeta[j], 1.e-4, 1.e-10) );
                }
                const double hk = 1.e-6;
                double fdk = ( mat->computeBetaC_PlaneStress(inv, kappa + hk)
                               - mat->computeBetaC_PlaneStress(inv, kappa - hk) ) / ( 2. * hk );
                CHECK( closeEnough(fdk, dBeta[2], 1.e-4, 1.e-10) );
                CHECK( dBeta[3] == 0. );

                // Gamma, the norm of the gradient of the plastic potential.
                auto dGam = mat->computeDGammaDZ_PlaneStress(inv, kappa);
                for ( int j = 0; j < 2; j++ ) {
                    double a = st.first + ( j == 0 ? h : 0. ), b = st.second + ( j == 1 ? h : 0. );
                    double c = st.first - ( j == 0 ? h : 0. ), d = st.second - ( j == 1 ? h : 0. );
                    double fd = ( mat->computeGamma_PlaneStress(mat->computeInvariants_PlaneStress(a, b), kappa)
                                  - mat->computeGamma_PlaneStress(mat->computeInvariants_PlaneStress(c, d), kappa) ) / ( 2. * h );
                    CHECK( closeEnough(fd, dGam[j], 1.e-4, 1.e-10) );
                }
                double fdgk = ( mat->computeGamma_PlaneStress(inv, kappa + hk)
                                - mat->computeGamma_PlaneStress(inv, kappa - hk) ) / ( 2. * hk );
                CHECK( closeEnough(fdgk, dGam[2], 1.e-4, 1.e-10) );
                CHECK( dGam[3] == 0. );
            }
        }
    }

    SECTION( "alpha_c derivative matches finite differences, and vanishes outside the mixed-sign wedge" ) {
        // alpha_c = sum <s_I>_-^2 / sum s_I^2 under plane stress, so it is
        // constant unless exactly one principal stress is negative.
        auto alphaC = [](double s1, double s2) {
            double num = ( s1 < 0. ? s1 * s1 : 0. ) + ( s2 < 0. ? s2 * s2 : 0. );
            double den = s1 * s1 + s2 * s2;
            return den > 0. ? num / den : 1.;
        };
        const double h = 1.e-7;

        for ( auto &st : std::vector< std::pair< double, double > >{ { 3.0, -6.0 }, { 8.0, -1.5 }, { 0.5, -9.0 } } ) {
            auto d = mat->computeDAlphaCDZ_PlaneStress(st.first, st.second);
            double fd1 = ( alphaC(st.first + h, st.second) - alphaC(st.first - h, st.second) ) / ( 2. * h );
            double fd2 = ( alphaC(st.first, st.second + h) - alphaC(st.first, st.second - h) ) / ( 2. * h );
            CHECK( closeEnough(fd1, d[0], 1.e-4, 1.e-9) );
            CHECK( closeEnough(fd2, d[1], 1.e-4, 1.e-9) );
            CHECK( d[2] == 0. );
            CHECK( d[3] == 0. );
        }

        for ( auto &st : std::vector< std::pair< double, double > >{ { 4.0, 1.5 }, { -5.0, -9.0 } } ) {
            auto d = mat->computeDAlphaCDZ_PlaneStress(st.first, st.second);
            for ( int i = 0; i < 4; i++ ) {
                CHECK( d[i] == 0. );
            }
        }
    }

    SECTION( "d omega / d z matches finite differences of the damage laws, for all three softening types" ) {
        // The derivatives are checked by perturbing the three history variables
        // that omega depends on, independently of how those variables are
        // reached. Seeding d(kappa)/dz with distinct unit-like patterns turns
        // the chain rule into three separate directional checks.
        const double hk = 1.e-9;

        for ( int stype : { 0, 1, 2 } ) {
            auto ir = std::make_shared<DynamicInputRecord>();
            ir->setField(2400.e-9, _IFT_Material_density);
            ir->setField(30000., _IFT_IsotropicLinearElasticMaterial_e);
            ir->setField(0.2, _IFT_IsotropicLinearElasticMaterial_n);
            ir->setField(0., _IFT_IsotropicLinearElasticMaterial_talpha);
            ir->setField(30., _IFT_ConcreteDPM2_fc);
            ir->setField(3., _IFT_ConcreteDPM2_ft);
            ir->setField(5.e-5, _IFT_ConcreteDPM2_wf);
            ir->setField(stype, _IFT_ConcreteDPM2_softeningType);
            auto m = std::make_unique<ConcreteDPM2>(1, nullptr);
            m->initializeFrom(ir);

            const double le = 0.1;
            const double rf = 1.;
            // kappaD above e0 so that damage is active; kappaOne/kappaTwo chosen
            // to land on both branches of the bilinear law.
            std::vector< std::array< double, 3 > > hist = {
                { 1.5e-4, 2.0e-6, 1.0e-6 },
                { 3.0e-4, 2.0e-5, 8.0e-6 },
                { 6.0e-4, 1.0e-4, 3.0e-5 },
                { 2.0e-4, 5.0e-6, 2.0e-6 }
            };
            std::vector< FloatArrayF< 4 > > dirs = {
                { 1., 0., 0., 0. }, { 0., 1., 0., 0. }, { 0.5, -0.3, 0.2, 0.7 }
            };

            for ( auto &h : hist ) {
                double kD = h[0], k1 = h[1], k2 = h[2];
                double omega = m->computeDamageParamTension(kD, k1, k2, le, 0., rf, nullptr);
                if ( !( omega > 1.e-6 && omega < 1. - 1.e-6 ) ) {
                    continue; // clamped: the derivative is zero by definition
                }
                for ( auto &dir : dirs ) {
                    auto dOm = m->computeDOmegaTensionDZ(kD, k1, k2, le, omega, rf, dir, dir, dir);
                    // Perturb all three history variables along dir.
                    for ( int i = 0; i < 4; i++ ) {
                        double op = m->computeDamageParamTension(kD + hk * dir[i], k1 + hk * dir[i], k2 + hk * dir[i], le, 0., rf, nullptr);
                        double om = m->computeDamageParamTension(kD - hk * dir[i], k1 - hk * dir[i], k2 - hk * dir[i], le, 0., rf, nullptr);
                        double fd = ( op - om ) / ( 2. * hk );
                        CHECK( closeEnough(fd, dOm[i], 2.e-3, 1.e-6) );
                    }
                }
            }

            // Compressive law: exponential, no element size.
            for ( auto &h : hist ) {
                double kD = h[0], k1 = h[1], k2 = h[2];
                double omega = m->computeDamageParamCompression(kD, k1, k2, 0., rf);
                if ( !( omega > 1.e-6 && omega < 1. - 1.e-6 ) ) {
                    continue;
                }
                for ( auto &dir : dirs ) {
                    auto dOm = m->computeDOmegaCompressionDZ(kD, k1, k2, omega, rf, dir, dir, dir);
                    for ( int i = 0; i < 4; i++ ) {
                        double op = m->computeDamageParamCompression(kD + hk * dir[i], k1 + hk * dir[i], k2 + hk * dir[i], 0., rf);
                        double om = m->computeDamageParamCompression(kD - hk * dir[i], k1 - hk * dir[i], k2 - hk * dir[i], 0., rf);
                        double fd = ( op - om ) / ( 2. * hk );
                        CHECK( closeEnough(fd, dOm[i], 2.e-3, 1.e-6) );
                    }
                }
            }
        }
    }

    SECTION( "psi and its derivative behave at the damage threshold" ) {
        const double eps0 = 3. / 30000.; // ft/E for the fixture
        FloatArrayF< 4 >unit = { 1., 0., 0., 0. };

        // Below the threshold: no contribution and no sensitivity.
        CHECK( mat->computePsiDamage(0.5 * eps0, 0.2 * eps0) == 0. );
        auto dBelow = mat->computeDPsiDamageDZ(0.5 * eps0, 0.2 * eps0, unit);
        for ( int i = 0; i < 4; i++ ) {
            CHECK( dBelow[i] == 0. );
        }

        // Already past the threshold at the start of the step: psi = 1, constant.
        CHECK( closeEnough(mat->computePsiDamage(3. * eps0, 2. * eps0), 1.) );
        auto dAbove = mat->computeDPsiDamageDZ(3. * eps0, 2. * eps0, unit);
        for ( int i = 0; i < 4; i++ ) {
            CHECK( dAbove[i] == 0. );
        }

        // Crossing step: psi is between 0 and 1 and its derivative matches a
        // finite difference with respect to the end-of-step value.
        const double kOld = 0.6 * eps0, kNew = 1.8 * eps0, h = 1.e-10;
        double psi = mat->computePsiDamage(kNew, kOld);
        CHECK( psi > 0. );
        CHECK( psi < 1. );
        double fd = ( mat->computePsiDamage(kNew + h, kOld) - mat->computePsiDamage(kNew - h, kOld) ) / ( 2. * h );
        auto dPsi = mat->computeDPsiDamageDZ(kNew, kOld, unit);
        CHECK( closeEnough(fd, dPsi[0], 1.e-4, 1.e-6) );
    }

    SECTION( "r'(theta) matches a finite difference of r(theta)" ) {
        const double h = 1.e-7;
        for ( double theta = 0.0; theta <= 1.0472; theta += 0.1 ) {
            double fd = ( mat->computeRFunction(theta + h) - mat->computeRFunction(theta - h) ) / ( 2. * h );
            CHECK( closeEnough(fd, mat->computeDRFunctionDTheta(theta), 1.e-5, 1.e-9) );
        }
    }

    SECTION( "The plane-stress bases are dual" ) {
        // B A = I2, B aPhi = 0, m.A = 0, m.aPhi = 1 and A B + aPhi (x) m = I3.
        // These relations underpin the P_omega form of the damage stiffness.
        for ( double phi : { 0.0, 0.3, 0.7854, 1.2, -0.4, 2.1 } ) {
            auto basis = ConcreteDPM2::computePlaneStressBasis(cos(phi), sin(phi) );
            auto BA = dot(basis.B, basis.A);
            CHECK( closeEnough(BA.at(1, 1), 1.) );
            CHECK( closeEnough(BA.at(2, 2), 1.) );
            CHECK( closeEnough(BA.at(1, 2), 0.) );
            CHECK( closeEnough(BA.at(2, 1), 0.) );

            auto BaPhi = dot(basis.B, basis.aPhi);
            CHECK( closeEnough(BaPhi.at(1), 0.) );
            CHECK( closeEnough(BaPhi.at(2), 0.) );

            auto mA = dot(basis.mVec, basis.A);
            CHECK( closeEnough(mA.at(1), 0.) );
            CHECK( closeEnough(mA.at(2), 0.) );

            CHECK( closeEnough(dot(basis.mVec, basis.aPhi), 1.) );

            auto I3 = dot(basis.A, basis.B) + dyad(basis.aPhi, basis.mVec);
            for ( int i = 1; i <= 3; i++ ) {
                for ( int j = 1; j <= 3; j++ ) {
                    CHECK( closeEnough(I3.at(i, j), i == j ? 1. : 0.) );
                }
            }
        }
    }

    SECTION( "computeStrainNorm is frame indifferent, a plain Euclidean norm is not" ) {
        // The norm of the plastic strain increment drives the damage history
        // variables of every material mode. It must be the norm of the tensor,
        // which is invariant under a rotation of the global axes; the Euclidean
        // norm of the engineering vector is not, since it weights the squares
        // of the engineering shear components by 1 instead of 1/2.
        for ( auto principal : std::vector< std::array< double, 3 > >{
                  { 1.e-4, -1.e-4, 0. },        // pure shear in the 1-2 plane
                  { 2.e-4, 0.5e-4, -1.e-4 },
                  { 3.e-4, 3.e-4, 1.e-4 } } ) { // equibiaxial: no shear at any phi
            const double e1 = principal [ 0 ], e2 = principal [ 1 ], e3 = principal [ 2 ];
            const double reference = sqrt(e1 * e1 + e2 * e2 + e3 * e3);

            for ( double phi : { 0.0, 0.2, 0.5236, 0.7854, 1.1, -0.3 } ) {
                const double c = cos(phi), s = sin(phi);
                // Tensor with principal values e1, e2 on axes rotated by phi
                // about x3, written in engineering notation.
                FloatArrayF< 6 >e;
                e.at(1) = e1 * c * c + e2 * s * s;
                e.at(2) = e1 * s * s + e2 * c * c;
                e.at(3) = e3;
                e.at(6) = ( e1 - e2 ) * 2. * s * c; // gamma_12 = 2 eps_12

                CHECK( closeEnough(StructuralMaterial::computeStrainNorm(e), reference, 1.e-10, 1.e-14) );
            }
        }

        // The worst case of the discrepancy: principal axes at 45 degrees to the
        // global ones turn a pure shear into engineering shear alone, and the
        // unweighted norm then overestimates by exactly sqrt(2).
        FloatArrayF< 6 >pureShear;
        pureShear.at(6) = 2.e-4;
        CHECK( closeEnough(StructuralMaterial::computeStrainNorm(pureShear), 1.e-4 * sqrt(2.), 1.e-10, 1.e-14) );
        CHECK( closeEnough(norm(pureShear) / StructuralMaterial::computeStrainNorm(pureShear), sqrt(2.), 1.e-10, 1.e-14) );
    }
}
