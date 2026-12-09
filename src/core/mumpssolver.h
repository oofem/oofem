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

#ifndef mumpssolver_h
#define mumpssolver_h

#include "sparselinsystemnm.h"
#include "sparsemtrx.h"
#include "convergedreason.h"

#include <memory>

///@name Input fields for MUMPSSolver
//@{
#define _IFT_MUMPSSolver_ordering "mumps_ordering"
#define _IFT_MUMPSSolver_memrelax "mumps_memrelax"
//@}

namespace oofem {
class Domain;
class EngngModel;
class FloatMatrix;

/**
 * Sparse direct solver MUMPS (MUltifrontal Massively Parallel sparse direct Solver, CeCILL-C license), its
 * sequential build (no MPI: the libraries dmumps_seq, mumps_common_seq, mpiseq_seq), threaded by OpenMP when MUMPS is
 * built with it and by the BLAS (OpenBLAS) it uses.
 *
 * Takes CompCol (unsymmetric, sym = 0) and SymCompCol (general symmetric, sym = 2: tangents need not be positive
 * definite) matrices, given to MUMPS in the centralized coordinate format; the values are those of the matrix,
 * without a copy. The MUMPS instance is kept: the analysis (job 1) is done again only when the structure of the
 * matrix changes (or another matrix is given), the factorization (job 2) when the matrix version changes, and
 * every solution only substitutes (job 3), several right hand sides at once in solve(A, B, X).
 *
 * Input: mumps_ordering (ICNTL(7): 7 automatic, the default; 0 AMD, 3 SCOTCH, 4 PORD, 5 METIS), mumps_memrelax
 * (ICNTL(14), percentage of extra workspace, default 30; doubled and the factorization retried when MUMPS runs
 * out of it).
 */
class OOFEM_EXPORT MUMPSSolver : public SparseLinearSystemNM
{
public:
    /// MUMPS instance and the matrix data (kept out of the header, which does not include MUMPS).
    struct Impl;

protected:
    std::unique_ptr< Impl >impl;
    int ordering = 7;
    int memRelax = 30;

    /// Analysis and factorization of A as needed (see the class description); false (with a warning) on error.
    bool prepare(SparseMtrx &A);
    /// Substitution for nrhs right hand sides stored in rhs (column major, leading dimension n), in place.
    bool substitute(double *rhs, int nrhs);

public:
    MUMPSSolver(Domain *d, EngngModel *m);
    virtual ~MUMPSSolver();

    ConvergedReason solve(SparseMtrx &A, FloatArray &b, FloatArray &x) override;
    ConvergedReason solve(SparseMtrx &A, FloatMatrix &B, FloatMatrix &X) override;
    void initializeFrom(const std::shared_ptr< InputRecord > &ir) override;
    const char *giveClassName() const override { return "MUMPSSolver"; }
    LinSystSolverType giveLinSystSolverType() const override { return ST_MUMPS; }
    SparseMtrxType giveRecommendedMatrix(bool symmetric) const override { return symmetric ? SMT_SymCompCol : SMT_CompCol; }
};
} // end namespace oofem
#endif // mumpssolver_h
