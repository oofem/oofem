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

#ifndef mklpardisosolver_h
#define mklpardisosolver_h

#include "sparselinsystemnm.h"
#include "sparsemtrx.h"
#include "convergedreason.h"
#include "intarray.h"

#define _IFT_MKLPardisoSolver_Name "mklpardiso"

namespace oofem {
class CompCol;

/**
 * Implements the solution of linear system of equation in the form @f$ A\cdot x=b @f$ using solvers
 * from MKL Pardiso. It will not work with Pardiso 5.0.
 * Only works with the CSC (compressed sparse column) sparse matrix implementation: SymCompCol (symmetric
 * indefinite, the stored lower triangle is the upper triangle of the rows Pardiso expects) and CompCol
 * (unsymmetric; given to Pardiso as its transpose, which it solves transposed, iparm[11] = 2).
 *
 * The Pardiso handle is kept between the solutions: the analysis (reordering and symbolic factorization,
 * phase 11) is done again only when the structure of the matrix changes (or another matrix is given), the
 * numerical factorization (phase 22) only when the matrix version changes, so that repeated solutions with
 * the same matrix (modified Newton, several right hand sides) only substitute (phase 33). The reordering is
 * the parallel nested dissection (iparm[1] = 3) and the factorization the two-level parallel one
 * (iparm[23] = 1), with the threads of OpenMP (omp_get_max_threads).
 *
 * @author Mikael Öhman
 */
class OOFEM_EXPORT MKLPardisoSolver : public SparseLinearSystemNM
{
protected:
    /// Pardiso internal data handle (void *pt[64]), zero when nothing is held.
    void *pt [ 64 ];
    /// Pardiso parameters (MKL_INT, 32 bit in the LP64 interface).
    int iparm [ 64 ];
    /// Matrix type of the held analysis (-2 symmetric indefinite, 11 unsymmetric), 0 if none.
    int mtype = 0;
    /// Matrix the analysis was done for, and a copy of its structure to detect a change.
    const CompCol *matrix = nullptr;
    IntArray colptr, rowind;
    /// Version of the matrix factorized, see SparseMtrx::giveVersion.
    SparseMtrx :: SparseMtrxVersionType version = 0;
    bool factorized = false;
    /// Counts of the phases (reported at the debug log level).
    long nAnalyses = 0, nFactorizations = 0, nSolutions = 0;

    /// Releases the memory held by Pardiso (phase -1).
    void release();

public:
    /**
     * Constructor.
     * @param d Domain which solver belongs to.
     * @param m Engineering model which solver belongs to.
     */
    MKLPardisoSolver(Domain * d, EngngModel * m);
    virtual ~MKLPardisoSolver();

    ConvergedReason solve(SparseMtrx &A, FloatArray &b, FloatArray &x) override;

    const char *giveClassName() const override { return "MKLPardisoSolver"; }
    LinSystSolverType giveLinSystSolverType() const override { return ST_MKLPardiso; }
    SparseMtrxType giveRecommendedMatrix(bool symmetric) const override { return symmetric ? SMT_SymCompCol : SMT_CompCol; }
};
} // end namespace oofem
#endif // mklpardisosolver_h
