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

#ifndef amgclsolver_h
#define amgclsolver_h

#include "sparselinsystemnm.h"
#include "sparsemtrx.h"
#include "convergedreason.h"

#include <memory>

///@name Input fields for AMGCLSolver
//@{
#define _IFT_AMGCLSolver_lstol "lstol"
#define _IFT_AMGCLSolver_lsiter "lsiter"
#define _IFT_AMGCLSolver_stype "amgcl_solver"
#define _IFT_AMGCLSolver_nullspace "amgcl_nullspace"
//@}

namespace oofem {
class Domain;
class EngngModel;

/**
 * Algebraic multigrid solver of the AMGCL library (D. Demidov, MIT license, header-only, git submodule
 * extern/amgcl): smoothed aggregation AMG with SPAI(0) smoothing as the preconditioner of a Krylov solver (CG
 * for symmetric matrices, BiCGStab otherwise), on the builtin OpenMP backend, so that all its phases run in
 * parallel.
 *
 * Takes the CompCol and SymCompCol matrices (see giveRecommendedMatrix). Their entries are copied into a
 * compressed row matrix for AMGCL: its structure is built when the structure of the matrix changes, its values
 * when the matrix version changes, and the AMG hierarchy is then rebuilt; repeated solves with the same matrix
 * (modified Newton) reuse it.
 *
 * For structural problems the rigid body modes, computed from the node coordinates, can be given to the
 * aggregation as the near null space (amgcl_nullspace 1). With the scalar (pointwise) aggregation they reduce the
 * iterations but make the hierarchy so much more expensive that it does not pay on the benchmark cubes (N=16: 14.4 s
 * instead of 4.3 s), so they are off by default.
 *
 * Input: lstol (relative residual tolerance, default 1e-6), lsiter (maximum of iterations, default 1000),
 * amgcl_solver (0 = by the symmetry of the matrix, 1 = CG, 2 = BiCGStab), amgcl_nullspace (0 = none, the default,
 * 1 = rigid body modes when all equations are displacements or rotations).
 */
class OOFEM_EXPORT AMGCLSolver : public SparseLinearSystemNM
{
public:
    /// Data of the AMGCL solver (kept out of the header, which does not include AMGCL).
    struct Impl;

protected:
    std::unique_ptr< Impl >impl;
    /// Relative residual tolerance.
    double tol = 1.e-6;
    /// Maximum number of iterations.
    int maxIter = 1000;
    /// Krylov solver: 0 by the symmetry of the matrix, 1 CG, 2 BiCGStab.
    int solverType = 0;
    /// Near null space: 0 none (the default), 1 rigid body modes (structural problems).
    int nullspaceType = 0;

public:
    AMGCLSolver(Domain *d, EngngModel *m);
    virtual ~AMGCLSolver();

    ConvergedReason solve(SparseMtrx &A, FloatArray &b, FloatArray &x) override;
    void initializeFrom(const std::shared_ptr< InputRecord > &ir) override;
    const char *giveClassName() const override { return "AMGCLSolver"; }
    LinSystSolverType giveLinSystSolverType() const override { return ST_AMGCL; }
    SparseMtrxType giveRecommendedMatrix(bool symmetric) const override { return symmetric ? SMT_SymCompCol : SMT_CompCol; }
};
} // end namespace oofem
#endif // amgclsolver_h
