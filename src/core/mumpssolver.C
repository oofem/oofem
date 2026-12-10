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

#include "mumpssolver.h"
#include "compcol.h"
#include "symcompcol.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "classfactory.h"
#include "logger.h"
#include "error.h"
#include "timer.h"

#include <dmumps_c.h>

#include <algorithm>
#include <vector>

#ifdef _OPENMP
 #include <omp.h>
#endif

// MUMPS parameters are documented with Fortran (1-based) indices
#define ICNTL(I) icntl [ ( I ) - 1 ]
#define INFOG(I) infog [ ( I ) - 1 ]

namespace oofem {
REGISTER_SparseLinSolver(MUMPSSolver, ST_MUMPS);

struct MUMPSSolver::Impl {
    DMUMPS_STRUC_C id;
    /// Symmetry of the instance (MUMPS sym, fixed at its initialization), -1 if there is none.
    int sym = -1;
    /// Matrix analysed, and a copy of its structure to detect a change.
    CompCol *matrix = nullptr;
    IntArray colptr, rowind;
    /// Coordinates of the entries (1-based), in the order of the values of the matrix.
    std::vector< MUMPS_INT >irn, jcn;
    bool analysed = false, factorized = false;
    SparseMtrx::SparseMtrxVersionType version = 0;
    long nAnalyses = 0, nFactorizations = 0, nSolutions = 0;

    void terminate()
    {
        if ( sym >= 0 ) {
            id.job = -2;
            dmumps_c(& id);
        }
        sym = -1;
        matrix = nullptr;
        analysed = factorized = false;
    }

    /// A new instance for matrices of symmetry s (job -1), with the output of MUMPS silenced.
    void initialize(int s)
    {
        terminate();
        id = DMUMPS_STRUC_C();
        id.job = -1;
        id.par = 1;               // the host takes part in the computation (sequential build)
        id.sym = s;
        id.comm_fortran = -987654; // USE_COMM_WORLD, a dummy communicator of the sequential build
        dmumps_c(& id);
        sym = s;
        id.ICNTL(1) = -1;  // error messages
        id.ICNTL(2) = -1;  // diagnostics
        id.ICNTL(3) = -1;  // global information
        id.ICNTL(4) = 0;   // print level
    }
};


MUMPSSolver::MUMPSSolver(Domain *d, EngngModel *m) : SparseLinearSystemNM(d, m), impl(std::make_unique< Impl >())
{}


MUMPSSolver::~MUMPSSolver()
{
    if ( impl->nSolutions > 0 ) {
        OOFEM_LOG_INFO("MUMPSSolver: %ld analyses, %ld factorizations, %ld solutions\n",
                       impl->nAnalyses, impl->nFactorizations, impl->nSolutions);
    }
    impl->terminate();
}


void
MUMPSSolver::initializeFrom(const std::shared_ptr< InputRecord > &ir)
{
    IR_GIVE_OPTIONAL_FIELD(ir, ordering, _IFT_MUMPSSolver_ordering);
    IR_GIVE_OPTIONAL_FIELD(ir, memRelax, _IFT_MUMPSSolver_memrelax);
}


bool
MUMPSSolver::prepare(SparseMtrx &A)
{
    Impl &s = * impl;
    CompCol *mat = dynamic_cast< CompCol * >( & A );
    if ( !mat ) {
        OOFEM_ERROR("MUMPS solver needs a CompCol or SymCompCol matrix");
    }
    int sym = dynamic_cast< SymCompCol * >( & A ) ? 2 : 0;

    bool sameStructure = s.analysed && mat == s.matrix && sym == s.sym &&
                         mat->giveColPtr().giveSize() == s.colptr.giveSize() &&
                         mat->giveRowIndex().giveSize() == s.rowind.giveSize() &&
                         std::equal( s.colptr.begin(), s.colptr.end(), mat->giveColPtr().begin() ) &&
                         std::equal( s.rowind.begin(), s.rowind.end(), mat->giveRowIndex().begin() );
    if ( !sameStructure ) {
        if ( sym != s.sym ) {
            s.initialize(sym);
        }
        s.analysed = s.factorized = false;
        s.colptr = mat->giveColPtr();
        s.rowind = mat->giveRowIndex();
        int n = mat->giveNumberOfColumns();
        std::size_t nnz = s.rowind.giveSize();
        s.irn.resize(nnz);
        s.jcn.resize(nnz);
        for ( int j = 0; j < n; ++j ) {
            for ( int k = s.colptr [ j ]; k < s.colptr [ j + 1 ]; ++k ) {
                s.irn [ k ] = s.rowind [ k ] + 1;
                s.jcn [ k ] = j + 1;
            }
        }
        s.id.n = n;
        s.id.nnz = ( MUMPS_INT8 ) nnz;
        s.id.nz = ( MUMPS_INT ) nnz; // read instead of nnz by older versions
        s.id.irn = s.irn.data();
        s.id.jcn = s.jcn.data();
        s.id.a = mat->giveValues().givePointer();
        s.id.ICNTL(7) = this->ordering;
        s.id.ICNTL(14) = this->memRelax;
#ifdef _OPENMP
        s.id.ICNTL(16) = omp_get_max_threads();
#endif
        s.id.job = 1;
        dmumps_c(& s.id);
        if ( s.id.INFOG(1) < 0 ) {
            OOFEM_WARNING("MUMPS analysis failed: INFOG(1) = %d, INFOG(2) = %d", s.id.INFOG(1), s.id.INFOG(2) );
            return false;
        }
        s.matrix = mat;
        s.analysed = true;
        s.nAnalyses++;
    }

    if ( !s.factorized || s.version != A.giveVersion() ) {
        s.id.a = mat->giveValues().givePointer();
#ifdef _OPENMP
        s.id.ICNTL(16) = omp_get_max_threads();
#endif
        for ( int attempt = 0; ; ++attempt ) {
            s.id.job = 2;
            dmumps_c(& s.id);
            // -8, -9: workspace too small for the pivoting; more of it and again
            if ( ( s.id.INFOG(1) == -8 || s.id.INFOG(1) == -9 ) && attempt < 4 ) {
                s.id.ICNTL(14) = std::max(2 * s.id.ICNTL(14), 20);
                OOFEM_LOG_INFO("MUMPS: workspace too small, factorization again with ICNTL(14) = %d\n", s.id.ICNTL(14) );
                continue;
            }
            break;
        }
        if ( s.id.INFOG(1) < 0 ) {
            OOFEM_WARNING("MUMPS factorization failed: INFOG(1) = %d, INFOG(2) = %d", s.id.INFOG(1), s.id.INFOG(2) );
            s.factorized = false;
            return false;
        }
        s.factorized = true;
        s.version = A.giveVersion();
        s.nFactorizations++;
    }
    return true;
}


bool
MUMPSSolver::substitute(double *rhs, int nrhs)
{
    Impl &s = * impl;
    s.id.rhs = rhs;
    s.id.nrhs = nrhs;
    s.id.lrhs = s.id.n;
    s.id.ICNTL(20) = 0; // dense right hand sides
    s.id.ICNTL(21) = 0; // centralized solution, in rhs
    s.id.job = 3;
    dmumps_c(& s.id);
    if ( s.id.INFOG(1) < 0 ) {
        OOFEM_WARNING("MUMPS solution failed: INFOG(1) = %d, INFOG(2) = %d", s.id.INFOG(1), s.id.INFOG(2) );
        return false;
    }
    s.nSolutions += nrhs;
    return true;
}


ConvergedReason
MUMPSSolver::solve(SparseMtrx &A, FloatArray &b, FloatArray &x)
{
    if ( b.giveSize() == 0 ) { // no equation (e.g. everything prescribed); MUMPS rejects N = 0
        x.clear();
        return CR_CONVERGED;
    }
    Timer timer;
    timer.startTimer();
    if ( !this->prepare(A) ) {
        return CR_FAILED;
    }
    x = b; // MUMPS overwrites the right hand side with the solution
    if ( x.giveSize() > 0 && !this->substitute(x.givePointer(), 1) ) {
        return CR_FAILED;
    }
    timer.stopTimer();
    OOFEM_LOG_DEBUG("MUMPSSolver: solution in %.2fs\n", timer.getWtime() );
    return CR_CONVERGED;
}


ConvergedReason
MUMPSSolver::solve(SparseMtrx &A, FloatMatrix &B, FloatMatrix &X)
{
    if ( A.giveNumberOfRows() != B.giveNumberOfRows() ) {
        OOFEM_ERROR("A and B matrix mismatch");
    }
    if ( B.giveNumberOfRows() == 0 ) { // no equation, see solve(A, b, x)
        X.resize( 0, B.giveNumberOfColumns() );
        return CR_CONVERGED;
    }
    if ( !this->prepare(A) ) {
        return CR_FAILED;
    }
    X = B; // column major: the right hand sides one after another, as MUMPS takes them
    if ( X.giveNumberOfColumns() > 0 && X.giveNumberOfRows() > 0 &&
         !this->substitute(X.givePointer(), X.giveNumberOfColumns() ) ) {
        return CR_FAILED;
    }
    return CR_CONVERGED;
}
} // end namespace oofem
