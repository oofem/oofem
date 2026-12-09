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

#include "mklpardisosolver.h"

#include "compcol.h"
#include "symcompcol.h"
#include "engngm.h"
#include "floatarray.h"
#include "verbose.h"
#include "timer.h"
#include "error.h"
#include "classfactory.h"
#include "convergedreason.h"
#include "logger.h"

#include <mkl.h>
#include <algorithm>

#ifdef _OPENMP
 #include <omp.h>
#endif

namespace oofem {
REGISTER_SparseLinSolver(MKLPardisoSolver, ST_MKLPardiso);

static_assert(sizeof( MKL_INT ) == sizeof( int ), "MKL LP64 interface (32 bit MKL_INT) expected: the index arrays of CompCol are int");

MKLPardisoSolver :: MKLPardisoSolver(Domain *d, EngngModel *m) : SparseLinearSystemNM(d, m)
{
    std :: fill(pt, pt + 64, nullptr);
    std :: fill(iparm, iparm + 64, 0);
}

MKLPardisoSolver :: ~MKLPardisoSolver()
{
    if ( this->nSolutions > 0 ) {
        OOFEM_LOG_INFO("MKLPardisoSolver: %ld analyses, %ld factorizations, %ld solutions\n",
                       this->nAnalyses, this->nFactorizations, this->nSolutions);
    }
    this->release();
}


void
MKLPardisoSolver :: release()
{
    if ( this->mtype != 0 ) {
        MKL_INT maxfct = 1, mnum = 1, phase = -1, mtype = this->mtype, n = 0, nrhs = 1, msglvl = 0, error = 0, idum = 0;
        double ddum = 0.;
        PARDISO(pt, & maxfct, & mnum, & mtype, & phase, & n, & ddum, & idum, & idum, & idum, & nrhs,
                iparm, & msglvl, & ddum, & ddum, & error);
    }
    std :: fill(pt, pt + 64, nullptr);
    this->mtype = 0;
    this->matrix = nullptr;
    this->factorized = false;
}


ConvergedReason MKLPardisoSolver :: solve(SparseMtrx &A, FloatArray &b, FloatArray &x)
{
    MKL_INT neqs = b.giveSize();
    x.resize(neqs);

    MKL_INT mtype = -2;        // Real symmetric indefinite matrix
    CompCol *mat = dynamic_cast< SymCompCol * >(&A);
    if ( !mat ) {
        mtype = 11;        // Real unsymmetric matrix
        mat = dynamic_cast< CompCol * >(&A);
        if ( !mat ) {
            OOFEM_ERROR("CompCol matrix needed for Pardiso solver");
        }
    }

    // Pardiso's CGS-implementation can't handle b = 0. The solution is then zero (x is resized above, which
    // keeps its previous values: returning those made Newton iterations with a zero residual stall).
    if ( b.computeSquaredNorm() == 0 ) {
        x.zero();
        return CR_CONVERGED;
    }

#ifdef _OPENMP
    mkl_set_num_threads( omp_get_max_threads() );
#endif

    MKL_INT *ia = mat->giveColPtr().givePointer();
    MKL_INT *ja = mat->giveRowIndex().givePointer();
    double *a = mat->giveValues().givePointer();
    MKL_INT maxfct = 1;         // Maximum number of numerical factorizations.
    MKL_INT mnum   = 1;         // Which factorization to use.
    MKL_INT msglvl = 0;         // Print statistical information
    MKL_INT nrhs = 1;           // Number of right hand sides.
    MKL_INT error  = 0;
    MKL_INT phase;
    MKL_INT idum = 0;
    double ddum = 0.;

    Timer timer;
    timer.startTimer();

    // The analysis is redone when another matrix, or a matrix of another type or structure, is given.
    bool sameStructure = mat == this->matrix && mtype == this->mtype &&
                         mat->giveColPtr().giveSize() == this->colptr.giveSize() &&
                         mat->giveRowIndex().giveSize() == this->rowind.giveSize() &&
                         std :: equal( this->colptr.begin(), this->colptr.end(), mat->giveColPtr().begin() ) &&
                         std :: equal( this->rowind.begin(), this->rowind.end(), mat->giveRowIndex().begin() );
    if ( !sameStructure ) {
        this->release();

        // Settings are here:
        // https://software.intel.com/en-us/articles/pardiso-parameter-table#table2
        std :: fill(iparm, iparm + 64, 0);
        iparm[0] = 1;         /* No solver default */
        iparm[1] = 3;         /* Fill-in reordering from METIS, the parallel (OpenMP) nested dissection */
        iparm[7] = 2;         /* Max numbers of iterative refinement steps. */ ///@todo I have no idea if this is suitable value. Examples use 2. / Mikael
        iparm[9] = 13;        /* Perturb the pivot elements with 1E-13 */
        // Scaling and maximum weighted matching (computed in the analysis, from the values of the matrix given
        // then). Without them the small pivots of saddle point systems (e.g. the pressure block of the coupled
        // u-p problems, mpm/FCSimpleColumn) fall below the perturbation threshold and are replaced by it: the
        // factorization then solves another system (16 of 32 pivots perturbed, a drained response instead of
        // the consolidation). Intel recommends both for symmetric indefinite matrices with such pivots too.
        iparm[10] = 1;        /* Scaling vectors */
        iparm[12] = 1;        /* Maximum weighted matching */
        if ( mtype == 11 ) {
            // the CSC arrays of A are the CSR arrays of A^T: solve the transposed system
            iparm[11] = 2;
        } else {
            iparm[23] = 1;    /* Two-level parallel factorization */
        }
        iparm[17] = -1;       /* Output: Number of nonzeros in the factor LU */
        iparm[18] = -1;       /* Output: Mflops for LU factorization */
        iparm[34] = 1;        /* C-based zero-based indexing (only in MKL) */

        /* -------------------------------------------------------------------- */
        /* ..  Reordering and Symbolic Factorization.  This step also allocates */
        /*     all memory that is necessary for the factorization.              */
        /* -------------------------------------------------------------------- */
        phase = 11;
        PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
                &neqs, a, ia, ja,
                &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
        this->mtype = mtype; // pt holds data to release from here on, even after an error
        if ( error != 0 ) {
            OOFEM_WARNING("Error during symbolic factorization: %d", error);
            this->release();
            return CR_FAILED;
        }
        this->matrix = mat;
        this->colptr = mat->giveColPtr();
        this->rowind = mat->giveRowIndex();
        this->factorized = false;
        this->nAnalyses++;
    }

    if ( !this->factorized || this->version != A.giveVersion() ) {
        /* -------------------------------------------------------------------- */
        /* ..  Numerical factorization.                                         */
        /* -------------------------------------------------------------------- */
        phase = 22;
        PARDISO(pt, &maxfct, &mnum, &mtype, &phase, &neqs,
                (void*)a, (int*)ia, (int*)ja,
                &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
        if ( error != 0 ) {
            OOFEM_WARNING("ERROR during numerical factorization: %d", error);
            this->factorized = false;
            return CR_FAILED;
        }
        this->factorized = true;
        this->version = A.giveVersion();
        this->nFactorizations++;
        OOFEM_LOG_DEBUG("Factorization completed ...\n");
        OOFEM_LOG_DEBUG ("Number of factorization MFLOPS = %d\n", iparm[18]);
    }

    /* -------------------------------------------------------------------- */
    /* ..  Back substitution and iterative refinement.                      */
    /* -------------------------------------------------------------------- */
    phase = 33;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase, &neqs,
        (void*)a, (int*)ia, (int*)ja,
        &idum, &nrhs, iparm, &msglvl, (void*)b.givePointer(), (void*)x.givePointer(), &error);

    if ( error != 0 ) {
        OOFEM_WARNING("ERROR during solution: %d, iparm(20) = %d", error, iparm[20-1]);
        return CR_FAILED;
    }
    this->nSolutions++;

    timer.stopTimer();
    OOFEM_LOG_INFO( "MKLPardisoSolver:  User time consumed by solution: %.2fs\n", timer.getUtime() );

    return CR_CONVERGED;
}
} // end namespace oofem
