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

#include <iml/cg.h>
#include <iml/gmres.h>

#include "imlsolver.h"
#include "sparsemtrx.h"
#include "floatarray.h"
#include "diagpre.h"
#include "voidprecond.h"
#include "compcol.h"
#include "iluprecond.h"
#include "icprecond.h"

#include <cmath>
#include <vector>
#ifdef _OPENMP
 #include <omp.h>
#endif
#include "verbose.h"
#include "ilucomprowprecond.h"
#include "linsystsolvertype.h"
#include "classfactory.h"

#ifdef TIME_REPORT
 #include "timer.h"
#endif

namespace oofem {
REGISTER_SparseLinSolver(IMLSolver, ST_IML)

#ifdef _OPENMP
namespace {
/**
 * Dot product of a and b over nt threads: partial sums of static blocks, added in the order of the threads (so the
 * result is reproducible for a given number of threads).
 */
double parallelDot(const FloatArray &a, const FloatArray &b, int nt)
{
    const int n = a.giveSize();
    std::vector< double >part(nt, 0.0);
 #pragma omp parallel num_threads(nt)
    {
        double s = 0.0;
 #pragma omp for schedule(static)
        for ( int i = 0; i < n; i++ ) {
            s += a [ i ] * b [ i ];
        }
        part [ omp_get_thread_num() ] = s;
    }
    double sum = 0.0;
    for ( double s : part ) {
        sum += s;
    }
    return sum;
}

/**
 * The conjugate gradient method of IML (iml/cg.h) with the vector operations in parallel (OpenMP), fused and without
 * temporaries, for large systems: the same formulas and convergence test; the matrix-vector products are parallel
 * themselves (CompCol, SymCompCol, DynCompRow), the preconditioner is applied as it is. The dot products sum static
 * blocks in the order of the threads, so the result is reproducible for a given number of threads (it differs from
 * the serial one in the rounding of the sums).
 */
int parallelCG(const SparseMtrx &A, FloatArray &x, const FloatArray &b, const Preconditioner &M, int &max_iter,
               double &tol, int nt)
{
    const int n = b.giveSize();
    FloatArray r(n), z, p(n), q;
    double normb = std::sqrt( parallelDot(b, b, nt) );
    A.times(x, q);
 #pragma omp parallel for schedule(static) num_threads(nt)
    for ( int i = 0; i < n; i++ ) {
        r [ i ] = b [ i ] - q [ i ];
    }
    if ( normb == 0.0 ) {
        normb = 1;
    }
    double resid = std::sqrt( parallelDot(r, r, nt) ) / normb;
    if ( resid <= tol ) {
        tol = resid;
        max_iter = 0;
        return 0;
    }

    double rho_1 = 0.0;
    std::vector< double >part(nt);
    for ( int it = 1; it <= max_iter; it++ ) {
        M.solve(r, z);
        double rho = parallelDot(r, z, nt);
        double beta = it == 1 ? 0.0 : rho / rho_1;
 #pragma omp parallel for schedule(static) num_threads(nt)
        for ( int i = 0; i < n; i++ ) {
            p [ i ] = it == 1 ? z [ i ] : z [ i ] + beta * p [ i ];
        }
        A.times(p, q);
        double alpha = rho / parallelDot(p, q, nt);
        // x += alpha p, r -= alpha q, and the norm of the new residual, in one sweep
        std::fill(part.begin(), part.end(), 0.0);
 #pragma omp parallel num_threads(nt)
        {
            double s = 0.0;
 #pragma omp for schedule(static)
            for ( int i = 0; i < n; i++ ) {
                x [ i ] += alpha * p [ i ];
                r [ i ] -= alpha * q [ i ];
                s += r [ i ] * r [ i ];
            }
            part [ omp_get_thread_num() ] = s;
        }
        double rr = 0.0;
        for ( double s : part ) {
            rr += s;
        }
        if ( ( resid = std::sqrt(rr) / normb ) <= tol ) {
            tol = resid;
            max_iter = it;
            return 0;
        }
        rho_1 = rho;
    }
    tol = resid;
    return 1;
}
} // end anonymous namespace
#endif

IMLSolver :: IMLSolver(Domain *d, EngngModel *m) : SparseLinearSystemNM(d, m),
    lhs(nullptr),
    solverType(IML_ST_CG),
    precondType(IML_VoidPrec),
    precondInit(true)
{}


void
IMLSolver :: initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    int val = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, val, _IFT_IMLSolver_stype);
    solverType = ( IMLSolverType ) val;

    tol = 1.e-5;
    IR_GIVE_OPTIONAL_FIELD(ir, tol, _IFT_IMLSolver_lstol);
    maxite = 200;
    IR_GIVE_OPTIONAL_FIELD(ir, maxite, _IFT_IMLSolver_lsiter);
    val = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, val, _IFT_IMLSolver_lsprecond);
    precondType = ( IMLPrecondType ) val;

    // create preconditioner
    if ( precondType == IML_DiagPrec ) {
        M = std::make_unique<DiagPreconditioner>();
    } else if ( precondType == IML_VoidPrec ) {
        M = std::make_unique<VoidPreconditioner>();
    } else if ( precondType == IML_ILU_CompRowPrec ) {
        M = std::make_unique<CompRow_ILUPreconditioner>();
    } else if ( precondType == IML_ILU_CompColPrec ) {
        M = std::make_unique<CompCol_ILUPreconditioner>();
    } else if ( precondType == IML_ICPrec ) {
        M = std::make_unique<CompCol_ICPreconditioner>();
    } else {
        throw ValueInputException(ir, _IFT_IMLSolver_lsprecond, "unknown preconditioner type");
    }

    // initialize precond attributes
    return M->initializeFrom(ir);
}


ConvergedReason
IMLSolver :: solve(SparseMtrx &A, FloatArray &b, FloatArray &x)
{
    int result;

    if ( x.giveSize() != b.giveSize() ) {
        OOFEM_ERROR("size mismatch");
    }

    // check preconditioner
    if ( M ) {
        if ( precondInit || lhs != &A || this->lhsVersion != A.giveVersion() ) {
            M->init(A);
        }
    } else {
        OOFEM_ERROR("preconditioner creation error");
    }

    lhs = &A;
    this->lhsVersion = A.giveVersion();

#ifdef TIME_REPORT
    Timer timer;
    timer.startTimer();
#endif

    int mi = this->maxite;
    double t = this->tol;
#ifdef _OPENMP
    const int nt = omp_get_max_threads();
    const bool parallel = nt > 1 && b.giveSize() >= SparseMtrx :: giveParallelMinSize() && !omp_in_parallel();
#else
    const int nt = 1;
    const bool parallel = false;
#endif
    if ( solverType == IML_ST_CG && parallel ) {
#ifdef _OPENMP
        result = parallelCG(* lhs, x, b, * M, mi, t, nt);
#endif
        OOFEM_LOG_INFO("CG(%s, %d threads): flag=%d, nite %d, achieved tol. %g\n", M->giveClassName(), nt, result, mi, t);
    } else if ( solverType == IML_ST_CG ) {
        result = CG(* lhs, x, b, * M, mi, t);
        OOFEM_LOG_INFO("CG(%s): flag=%d, nite %d, achieved tol. %g\n", M->giveClassName(), result, mi, t);
    } else if ( solverType == IML_ST_GMRES ) {
        int restart = 100;
        FloatMatrix H(restart + 1, restart); // storage for upper Hesenberg
        result = GMRES(* lhs, x, b, * M, H, restart, mi, t);
        OOFEM_LOG_INFO("GMRES(%s): flag=%d, nite %d, achieved tol. %g\n", M->giveClassName(), result, mi, t);
    } else {
        OOFEM_ERROR("unknown lsover type");
    }

#ifdef TIME_REPORT
    timer.stopTimer();
    OOFEM_LOG_INFO( "IMLSolver info: user time consumed by solution: %.2fs\n", timer.getUtime() );
#endif

    return (result == 0)?CR_CONVERGED:CR_DIVERGED_ITS;
}
} // end namespace oofem
