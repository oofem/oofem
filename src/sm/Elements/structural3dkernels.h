/*
 *
 *                 #####    #####   ######  ######  ###   ###
 *               ##   ##  ##   ##  ##      ##      ## ### ##
 *              ##   ##  ##   ##  ####    ####    ##  #  ##
 *             ##   ##  ##   ##  ##      ##      ##     ##
 *            ##   ##  ##   ##  ##      ##      ##     ##
 *            #####    #####   ##      ######  ##     ##
 *
 *
 *             OOFEM : Object Oriented Finite Element Code
 *
 *               Copyright (C) 1993 - 2025   Borek Patzak
 *
 *
 *
 *       Czech Technical University, Faculty of Civil Engineering,
 *   Department of Structural Mechanics, 166 29 Prague, Czech Republic
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#ifndef structural3dkernels_h
#define structural3dkernels_h

/**
 * @file
 * Fixed size kernels of small strain 3D solid elements (LSpace, LTRSpace).
 *
 * The generic NLStructuralElement::giveInternalForcesVector works with dynamically sized arrays:
 * every integration point builds the B matrix through FloatMatrix temporaries, multiplies it with
 * dynamically sized loops, and evaluates the Jacobian twice (dN/dx in computeBmatrixAt, det J
 * again in computeVolumeAround). The kernels here do the same arithmetic with fixed size arrays
 * on the stack: dN/dx and det J come from one call of the fixed size interpolation kernel, and
 * the products B.u and B^T.sigma are evaluated by loops of known length.
 *
 * The products are summed in the same order as FloatArray::beProductOf and
 * FloatArray::plusProduct, and B is kept dense (zeros included), so the results are bitwise
 * identical to the generic path (including the propagation of NaN unknowns).
 */

#include "sm/Elements/structural3delement.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "sm/Materials/structuralms.h"
#include "sm/Materials/structuralmaterial.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "error.h"

#include <cmath>
#include <typeinfo>

namespace oofem {
/**
 * Strain-displacement matrix of a 3D solid element with NN nodes, in the layout of
 * Structural3DElement::computeBmatrixAt (rows: eps_x, eps_y, eps_z, gamma_yz, gamma_zx,
 * gamma_xy; columns: u, v, w of node 1, node 2, ...).
 * @param dNdx Shape function derivatives (row i: d/dx_i, column: node) for the normal strains.
 * @param dNdxShear Shape function derivatives for the shear strains (differ from dNdx for
 * reduced shear integration, see LSpace).
 */
template< std::size_t NN >
inline FloatMatrixF< 6, 3 * NN >giveBmatrix3d(const FloatMatrixF< 3, NN > &dNdx, const FloatMatrixF< 3, NN > &dNdxShear)
{
    FloatMatrixF< 6, 3 * NN >B; // zero initialized
    for ( std::size_t i = 0; i < NN; ++i ) {
        B(0, 3 * i + 0) = dNdx(0, i);
        B(1, 3 * i + 1) = dNdx(1, i);
        B(2, 3 * i + 2) = dNdx(2, i);

        B(4, 3 * i + 0) = B(3, 3 * i + 1) = dNdxShear(2, i);
        B(5, 3 * i + 0) = B(3, 3 * i + 2) = dNdxShear(1, i);
        B(5, 3 * i + 1) = B(4, 3 * i + 2) = dNdxShear(0, i);
    }
    return B;
}


/**
 * Debug check of the fixed size B matrix and volume against the generic ones (exact equality: the
 * same kernels are evaluated). Stops with an error if they differ.
 */
template< std::size_t NN >
void checkBmatrix3d(const Element &e, const FloatMatrix &Bgeneric, double dVgeneric, const FloatMatrixF< 6, 3 * NN > &B, double dV)
{
    bool same = Bgeneric.giveNumberOfRows() == 6 && Bgeneric.giveNumberOfColumns() == ( int ) ( 3 * NN ) && dVgeneric == dV;
    for ( std::size_t i = 0; same && i < 6; ++i ) {
        for ( std::size_t j = 0; same && j < 3 * NN; ++j ) {
            same = Bgeneric.at(i + 1, j + 1) == B(i, j);
        }
    }
    if ( !same ) {
        OOFEM_ERROR("fixed size B matrix or volume differs from the generic one (element %d)", e.giveNumber() );
    }
}


/**
 * Internal forces f = sum_gp B^T.sigma dV of a small strain 3D solid element with NN nodes,
 * evaluated with fixed size arrays (see the file description). The caller is responsible for
 * using it only where the generic path would do the same: small strains (nlGeometry == 0), no
 * material orientation (matRotation), active element, and an element whose B matrix and volume
 * are those of Structural3DElement (or what dNdxAt computes).
 *
 * @param e Element.
 * @param answer Internal forces.
 * @param u Element displacements (initial displacements already subtracted).
 * @param tStep Time step.
 * @param useUpdatedGpRecord If 1, the stresses stored in the material statuses are used.
 * @param dNdxAt Callable (GaussPoint *gp, FloatMatrixF<3,NN> &dNdx, FloatMatrixF<3,NN> &dNdxShear)
 * returning det J and filling the shape function derivatives at gp.
 * @param checkAt Callable (GaussPoint *gp, const FloatMatrixF<6,3NN> &B, double dV), called only in
 * Debug builds: the element compares B and dV with its generic computeBmatrixAt (protected, so
 * not callable from here) and computeVolumeAround, see checkBmatrix3d.
 */
template< std::size_t NN, class DNdxAt, class CheckAt >
void giveInternalForcesVector3d(Structural3DElement &e, FloatArray &answer, const FloatArray &u, TimeStep *tStep,
                                int useUpdatedGpRecord, DNdxAt dNdxAt, CheckAt checkAt)
{
    const FloatArrayF< 3 * NN >ue(u);
    FloatArrayF< 3 * NN >f; // zero initialized
    StructuralCrossSection *cs = e.giveStructuralCrossSection();

    for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
        FloatMatrixF< 3, NN >dNdx, dNdxShear;
        double detJ = dNdxAt(gp, dNdx, dNdxShear);
        auto B = giveBmatrix3d(dNdx, dNdxShear);
        // the same as Structural3DElement::computeVolumeAround
        double dV = std::fabs(detJ) * gp->giveWeight();

#ifdef DEBUG
        checkAt(gp, B, dV);
#else
        ( void ) checkAt;
#endif

        FloatArrayF< 6 >stress;
        if ( useUpdatedGpRecord == 1 ) {
            auto status = static_cast< StructuralMaterialStatus * >( cs->giveMaterial(gp)->giveStatus(gp) );
            stress = FloatArrayF< 6 >( status->giveStressVector() );
        } else {
            // the same as Structural3DElement::computeStressVector without material orientation
            stress = cs->giveRealStress_3d(dot(B, ue), gp, tStep);
        }
        // f_i += (sum_j B_ji sigma_j) dV, the order of FloatArray::plusProduct
        f += Tdot(B, stress) * dV;
    }
    answer = f;
}


/**
 * Stiffness matrix K = sum_gp B^T.D.B dV of a small strain 3D solid element with NN nodes,
 * evaluated with fixed size arrays (see the file description and giveInternalForcesVector3d for the
 * conditions of use; the element has one integration rule). The products are those of
 * NLStructuralElement::computeStiffnessMatrix (FloatMatrix::beProductOf for D.B, then
 * plusProductSymmUpper and symmetrized, or plusProductUnsym if the material stiffness is not
 * symmetric), in the same order, so the results are bitwise identical to the generic path (in
 * builds without LAPACK, which evaluates the generic products by BLAS).
 *
 * @param e Element.
 * @param answer Stiffness matrix.
 * @param rMode Material response mode.
 * @param tStep Time step.
 * @param dNdxAt Callable (GaussPoint *gp, FloatMatrixF<3,NN> &dNdx, FloatMatrixF<3,NN> &dNdxShear)
 * returning det J and filling the shape function derivatives at gp.
 * @param checkAt Callable (GaussPoint *gp, const FloatMatrixF<6,3NN> &B, double dV), called only in
 * Debug builds (see giveInternalForcesVector3d).
 */
template< std::size_t NN, class DNdxAt, class CheckAt >
void giveStiffnessMatrix3d(Structural3DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep,
                           DNdxAt dNdxAt, CheckAt checkAt)
{
    constexpr std::size_t N = 3 * NN;
    StructuralCrossSection *cs = e.giveStructuralCrossSection();
    const bool symmetric = cs->isCharacteristicMtrxSymmetric(rMode);
    FloatMatrixF< N, N >K; // zero initialized

    for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
        FloatMatrixF< 3, NN >dNdx, dNdxShear;
        double detJ = dNdxAt(gp, dNdx, dNdxShear);
        auto B = giveBmatrix3d(dNdx, dNdxShear);
        // the same as Structural3DElement::computeVolumeAround
        double dV = std::fabs(detJ) * gp->giveWeight();

#ifdef DEBUG
        checkAt(gp, B, dV);
#else
        ( void ) checkAt;
#endif

        // the same as Structural3DElement::computeConstitutiveMatrixAt without material orientation
        FloatMatrixF< 6, 6 >D = cs->giveStiffnessMatrix_3d(rMode, gp, tStep);

        // DB = D.B, summed as FloatMatrix::beProductOf
        FloatMatrixF< 6, N >DB;
        for ( std::size_t i = 0; i < 6; ++i ) {
            for ( std::size_t j = 0; j < N; ++j ) {
                double coeff = 0.;
                for ( std::size_t k = 0; k < 6; ++k ) {
                    coeff += D(i, k) * B(k, j);
                }
                DB(i, j) = coeff;
            }
        }
        // K += B^T.DB dV, summed as FloatMatrix::plusProductSymmUpper (upper triangle) or plusProductUnsym
        for ( std::size_t i = 0; i < N; ++i ) {
            for ( std::size_t j = symmetric ? i : 0; j < N; ++j ) {
                double summ = 0.;
                for ( std::size_t k = 0; k < 6; ++k ) {
                    summ += B(k, i) * DB(k, j);
                }
                K(i, j) += summ * dV;
            }
        }
    }

    if ( symmetric ) {
        // FloatMatrix::symmetrized
        for ( std::size_t i = 1; i < N; ++i ) {
            for ( std::size_t j = 0; j < i; ++j ) {
                K(i, j) = K(j, i);
            }
        }
    }
    answer = K;
}
} // end namespace oofem
#endif // structural3dkernels_h
