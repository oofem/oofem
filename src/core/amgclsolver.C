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

#include "amgclsolver.h"
#include "compcol.h"
#include "symcompcol.h"
#include "floatarray.h"
#include "domain.h"
#include "dofmanager.h"
#include "dof.h"
#include "classfactory.h"
#include "logger.h"
#include "error.h"
#include "timer.h"

#include <amgcl/backend/builtin.hpp>
#include <amgcl/adapter/crs_tuple.hpp>
#include <amgcl/make_solver.hpp>
#include <amgcl/amg.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/relaxation/spai0.hpp>
#include <amgcl/solver/cg.hpp>
#include <amgcl/solver/bicgstab.hpp>

#include <algorithm>
#include <cmath>
#include <tuple>
#include <vector>

namespace oofem {
REGISTER_SparseLinSolver(AMGCLSolver, ST_AMGCL);

namespace {
typedef amgcl::backend::builtin< double >Backend;
typedef amgcl::amg< Backend, amgcl::coarsening::smoothed_aggregation, amgcl::relaxation::spai0 >Precond;
typedef amgcl::make_solver< Precond, amgcl::solver::cg< Backend > >CGSolver;
typedef amgcl::make_solver< Precond, amgcl::solver::bicgstab< Backend > >BiCGStabSolver;
} // end anonymous namespace


/**
 * The compressed row copy of the matrix and the AMGCL solver built for it.
 */
struct AMGCLSolver::Impl {
    /// Matrix the structure was built for, and a copy of its column pointers and row indices to detect a change.
    const CompCol *matrix = nullptr;
    bool symmetric = false;
    IntArray colptr, rowind;
    /// Matrix version the values and the solver were built for.
    SparseMtrx::SparseMtrxVersionType version = -1;
    bool built = false;

    /// Compressed rows of the full matrix (both triangles of a symmetric one).
    std::ptrdiff_t n = 0;
    std::vector< std::ptrdiff_t >ptr, col;
    std::vector< double >val;
    /// Index into the values of the CompCol matrix of every entry of val.
    std::vector< int >src;

    /// Near null space (rows of the matrix x modes, row major), empty if none.
    int nullspaceCols = 0;
    std::vector< double >nullspace;

    std::unique_ptr< CGSolver >cg;
    std::unique_ptr< BiCGStabSolver >bicgstab;

    /// Whether the structure of A differs from the one the compressed rows were built for.
    bool structureChanged(CompCol &A, bool sym) const
    {
        return & A != matrix || sym != symmetric || !built ||
               A.giveColPtr().giveSize() != colptr.giveSize() || A.giveRowIndex().giveSize() != rowind.giveSize() ||
               !std::equal( colptr.begin(), colptr.end(), A.giveColPtr().begin() ) ||
               !std::equal( rowind.begin(), rowind.end(), A.giveRowIndex().begin() );
    }

    /// Builds the structure of the compressed rows (and src) from A.
    void buildStructure(CompCol &A, bool sym)
    {
        matrix = & A;
        symmetric = sym;
        colptr = A.giveColPtr();
        rowind = A.giveRowIndex();
        n = A.giveNumberOfColumns();

        // count the entries of every row: entry (i, j) of column j, and (j, i) for the strict lower triangle
        // of a symmetric matrix
        std::vector< std::ptrdiff_t >count(n + 1, 0);
        for ( std::ptrdiff_t j = 0; j < n; ++j ) {
            for ( int k = colptr [ j ]; k < colptr [ j + 1 ]; ++k ) {
                int i = rowind [ k ];
                count [ i + 1 ]++;
                if ( sym && i != j ) {
                    count [ j + 1 ]++;
                }
            }
        }
        ptr.assign(n + 1, 0);
        for ( std::ptrdiff_t i = 0; i < n; ++i ) {
            ptr [ i + 1 ] = ptr [ i ] + count [ i + 1 ];
        }
        col.resize(ptr [ n ]);
        src.resize(ptr [ n ]);
        val.resize(ptr [ n ]);
        // columns are visited in increasing order, so the entries of every row come sorted by column, except the
        // mirrored (j, i) entries of a symmetric matrix, which are sorted below
        std::vector< std::ptrdiff_t >pos( ptr.begin(), ptr.end() - 1 );
        for ( std::ptrdiff_t j = 0; j < n; ++j ) {
            for ( int k = colptr [ j ]; k < colptr [ j + 1 ]; ++k ) {
                int i = rowind [ k ];
                col [ pos [ i ] ] = j;
                src [ pos [ i ]++ ] = k;
                if ( sym && i != j ) {
                    col [ pos [ j ] ] = i;
                    src [ pos [ j ]++ ] = k;
                }
            }
        }
        if ( sym ) {
            std::vector< std::pair< std::ptrdiff_t, int > >row;
            for ( std::ptrdiff_t i = 0; i < n; ++i ) {
                row.clear();
                for ( std::ptrdiff_t p = ptr [ i ]; p < ptr [ i + 1 ]; ++p ) {
                    row.emplace_back(col [ p ], src [ p ]);
                }
                std::sort( row.begin(), row.end() );
                for ( std::ptrdiff_t p = ptr [ i ]; p < ptr [ i + 1 ]; ++p ) {
                    col [ p ] = row [ p - ptr [ i ] ].first;
                    src [ p ] = row [ p - ptr [ i ] ].second;
                }
            }
        }
        built = true;
        version = -1;
    }

    /// Copies the values of A into the compressed rows.
    void copyValues(const CompCol &A)
    {
        const std::size_t nz = val.size();
        for ( std::size_t p = 0; p < nz; ++p ) {
            val [ p ] = A.values(src [ p ]);
        }
    }
};


/**
 * Rigid body modes of the structural equations of domain d as the near null space of the aggregation: 3 (2D) or 6
 * (3D) modes, the translations and the rotations about the centroid of the nodes, evaluated for every equation from
 * its DOF type and the coordinates of its node. Returns 0 (no null space) if some equation is not a displacement
 * or rotation, or if the equations are not numbered 1..neq without gaps.
 */
static int rigidBodyModes(Domain *d, std::ptrdiff_t neq, std::vector< double > &B)
{
    // the dimension: 3D if some equation is a z displacement or an x/y rotation
    bool space = false;
    double centroid[ 3 ] = { 0., 0., 0. };
    int nnodes = 0;
    for ( auto &dman : d->giveDofManagers() ) {
        for ( Dof *dof : * dman ) {
            int eq = dof->isPrimaryDof() ? dof->__giveEquationNumber() : 0;
            if ( eq <= 0 ) {
                continue;
            }
            DofIDItem id = dof->giveDofID();
            if ( id != D_u && id != D_v && id != D_w && id != R_u && id != R_v && id != R_w ) {
                return 0; // not a (purely) structural problem
            }
            if ( id == D_w || id == R_u || id == R_v ) {
                space = true;
            }
        }
        for ( int i = 0; i < 3; ++i ) {
            centroid [ i ] += dman->giveCoordinate(i + 1);
        }
        nnodes++;
    }
    if ( nnodes == 0 ) {
        return 0;
    }
    for ( double &c : centroid ) {
        c /= nnodes;
    }

    const int cols = space ? 6 : 3;
    B.assign(neq * cols, 0.);
    std::vector< char >seen(neq, 0);
    for ( auto &dman : d->giveDofManagers() ) {
        double x = dman->giveCoordinate(1) - centroid [ 0 ];
        double y = dman->giveCoordinate(2) - centroid [ 1 ];
        double z = dman->giveCoordinate(3) - centroid [ 2 ];
        for ( Dof *dof : * dman ) {
            int eq = dof->isPrimaryDof() ? dof->__giveEquationNumber() : 0;
            if ( eq <= 0 ) {
                continue;
            }
            if ( eq > neq ) {
                return 0;
            }
            double *row = & B [ ( eq - 1 ) * cols ];
            seen [ eq - 1 ] = 1;
            DofIDItem id = dof->giveDofID();
            if ( space ) {
                // modes: translations x, y, z; rotations about x, y, z
                switch ( id ) {
                case D_u: row [ 0 ] = 1.; row [ 4 ] = z; row [ 5 ] = -y; break;
                case D_v: row [ 1 ] = 1.; row [ 3 ] = -z; row [ 5 ] = x; break;
                case D_w: row [ 2 ] = 1.; row [ 3 ] = y; row [ 4 ] = -x; break;
                case R_u: row [ 3 ] = 1.; break;
                case R_v: row [ 4 ] = 1.; break;
                case R_w: row [ 5 ] = 1.; break;
                default: break;
                }
            } else {
                // modes: translations x, y; rotation about z
                switch ( id ) {
                case D_u: row [ 0 ] = 1.; row [ 2 ] = -y; break;
                case D_v: row [ 1 ] = 1.; row [ 2 ] = x; break;
                case R_w: row [ 2 ] = 1.; break;
                default: break;
                }
            }
        }
    }
    if ( std::find(seen.begin(), seen.end(), 0) != seen.end() ) {
        return 0; // some equation not found among the DOFs (numbering of another kind)
    }
    return cols;
}


AMGCLSolver::AMGCLSolver(Domain *d, EngngModel *m) : SparseLinearSystemNM(d, m), impl(std::make_unique< Impl >())
{}


AMGCLSolver::~AMGCLSolver() = default;


void
AMGCLSolver::initializeFrom(const std::shared_ptr< InputRecord > &ir)
{
    IR_GIVE_OPTIONAL_FIELD(ir, tol, _IFT_AMGCLSolver_lstol);
    IR_GIVE_OPTIONAL_FIELD(ir, maxIter, _IFT_AMGCLSolver_lsiter);
    IR_GIVE_OPTIONAL_FIELD(ir, solverType, _IFT_AMGCLSolver_stype);
    IR_GIVE_OPTIONAL_FIELD(ir, nullspaceType, _IFT_AMGCLSolver_nullspace);
}


ConvergedReason
AMGCLSolver::solve(SparseMtrx &A, FloatArray &b, FloatArray &x)
{
    CompCol *cc = dynamic_cast< CompCol * >( & A );
    if ( !cc ) {
        OOFEM_ERROR("AMGCL solver needs a CompCol or SymCompCol matrix");
    }
    bool sym = dynamic_cast< SymCompCol * >( & A ) != nullptr;
    if ( x.giveSize() != b.giveSize() ) {
        x.resize( b.giveSize() );
    }
    if ( b.giveSize() == 0 ) { // no equation (e.g. everything prescribed)
        return CR_CONVERGED;
    }

    Impl &s = * this->impl;
    Timer timer;
    timer.startTimer();
    bool setup = false;
    if ( s.structureChanged(* cc, sym) ) {
        s.buildStructure(* cc, sym);
        s.nullspaceCols = 0;
        s.nullspace.clear();
        if ( this->nullspaceType == 1 ) {
            s.nullspaceCols = rigidBodyModes(this->domain, s.n, s.nullspace);
            if ( s.nullspaceCols == 0 ) {
                s.nullspace.clear();
            }
        }
    }
    if ( s.version != A.giveVersion() ) {
        s.copyValues(* cc);
        s.version = A.giveVersion();

        // the AMG hierarchy, rebuilt for the new values
        Precond::params pprm;
        if ( s.nullspaceCols > 0 ) {
            pprm.coarsening.nullspace.cols = s.nullspaceCols;
            pprm.coarsening.nullspace.B = s.nullspace;
        }
        auto matrix = std::tie(s.n, s.ptr, s.col, s.val);
        bool useCG = this->solverType == 1 || ( this->solverType == 0 && sym );
        s.cg.reset();
        s.bicgstab.reset();
        if ( useCG ) {
            CGSolver::params prm;
            prm.precond = pprm;
            prm.solver.tol = this->tol;
            prm.solver.maxiter = this->maxIter;
            s.cg = std::make_unique< CGSolver >(matrix, prm);
        } else {
            BiCGStabSolver::params prm;
            prm.precond = pprm;
            prm.solver.tol = this->tol;
            prm.solver.maxiter = this->maxIter;
            s.bicgstab = std::make_unique< BiCGStabSolver >(matrix, prm);
        }
        setup = true;
    }
    timer.stopTimer();
    double setupTime = timer.getWtime();

    // x is the initial guess (as in IMLSolver)
    auto rhs = amgcl::make_iterator_range( b.givePointer(), b.givePointer() + b.giveSize() );
    auto sol = amgcl::make_iterator_range( x.givePointer(), x.givePointer() + x.giveSize() );
    std::size_t iters;
    double error;
    timer.startTimer();
    if ( s.cg ) {
        std::tie(iters, error) = ( * s.cg )(rhs, sol);
    } else {
        std::tie(iters, error) = ( * s.bicgstab )(rhs, sol);
    }
    timer.stopTimer();

    OOFEM_LOG_INFO("AMGCL(%s%s): %d iterations, relative residual %g%s, setup %.3fs, solve %.3fs\n",
                   s.cg ? "CG" : "BiCGStab", s.nullspaceCols ? ", rigid body modes" : "", ( int ) iters, error,
                   setup ? "" : " (hierarchy reused)", setupTime, timer.getWtime() );

    if ( !std::isfinite(error) ) {
        return CR_FAILED;
    }
    return error <= this->tol ? CR_CONVERGED : CR_DIVERGED_ITS;
}
} // end namespace oofem
