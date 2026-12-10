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

#ifndef threadprivatevector_h
#define threadprivatevector_h

#include "floatarray.h"

#include <cstdlib>
#include <vector>
#ifdef _OPENMP
 #include <omp.h>
#endif

namespace oofem {
/**
 * Lock-free assembly of a global vector (and of the optional vector of squared norms per dof id)
 * by OpenMP threads.
 *
 * Every thread scatters its contributions into its own private copy of the global vector, so the
 * element loop needs no critical section (which serialized the scatter and limited the speedup of
 * the threaded internal force assembly). After the parallel region, reduce() adds the private
 * copies to the global vector. The copies are summed in the order of thread numbers, so for a given
 * number of threads and a static loop schedule the result does not depend on the run-time
 * scheduling of the threads (unlike the assembly in a critical section, whose summation order
 * varies from run to run). With a dynamic or guided schedule (guided is the default, see
 * setDefaultLoopSchedule()) the assignment of loop iterations to threads, and thus the rounding of
 * the sums, may differ from run to run.
 *
 * When only one thread is available (or OpenMP is not used), local() returns the global vector
 * itself and no copies are made, so the serial result is bitwise identical to direct assembly.
 *
 * The private copies cost (number of threads) x (vector size) memory and their zeroing and summation
 * is proportional to it; this is small compared to the evaluation of element contributions, but it
 * makes the class unsuitable for loops which assemble only a few contributions to a large vector.
 *
 * Usage:
 * @code
 * ThreadPrivateVector acc(answer, eNorms);
 * #pragma omp parallel num_threads(acc.giveNumberOfThreads())
 * {
 *     FloatArray &a = acc.local();
 *     FloatArray *n = acc.localNorms();
 *     #pragma omp for schedule(runtime) nowait
 *     for ( int i = 1; i <= nelem; i++ ) { ...; a.assemble(fe, loc); }
 * }
 * acc.reduce();
 * @endcode
 */
class ThreadPrivateVector
{
    /// Global vector assembled to.
    FloatArray &answer;
    /// Optional global vector of squared norms (per dof id), may be nullptr.
    FloatArray *norms;
    /// Private copies of answer and norms, one per thread (empty when assembling directly).
    std::vector< FloatArray >parts, normParts;

public:
    /**
     * Sets the schedule of the schedule(runtime) assembly loops to guided, unless the user chose a
     * schedule with the OMP_SCHEDULE environment variable (which then stays in effect, e.g.
     * OMP_SCHEDULE=static makes the assembled vectors bitwise reproducible for a given number of
     * threads; the whole analysis is not reproducible yet, because the matrices are still
     * assembled in a critical section, in a varying order).
     *
     * Why guided: the default runtime schedule of libgomp is dynamic with chunk 1, which hands out
     * neighbouring elements to different threads one by one. Each thread then touches its whole
     * private copy of the vector and loses the reuse of nodal data shared by neighbouring
     * elements. For cheap elements this costs more than the critical section it replaced:
     * measured internal force assembly (nonlinear idm1 cube, N=12, i9-9900K, 4 / 8 threads):
     *
     *   schedule     LSpace (8 IPs)   LTRSpace (1 IP)
     *   critical     6.10 / 3.66 s    6.21 / 4.12 s   (before thread-private vectors)
     *   static       6.01 / 3.57 s    6.04 / 3.93 s
     *   dynamic,1    5.70 / 3.37 s    6.81 / 4.30 s   (libgomp default)
     *   dynamic,32   5.54 / 3.32 s    5.69 / 3.12 s
     *   guided       5.32 / 3.17 s    5.69 / 3.28 s
     *
     * Guided starts with large contiguous chunks (locality, like static) and ends with small ones
     * (load balance, e.g. on hybrid CPUs or around a damaged zone); it needs no chunk size tuned to
     * the element cost. Like dynamic, it does not give bitwise reproducible results.
     *
     * The schedule is an OpenMP internal control variable of the calling thread; it is set once,
     * by the thread constructing the first ThreadPrivateVector (the thread running the analysis).
     * Other loops using schedule(runtime) in the same program are affected as well.
     */
    static void setDefaultLoopSchedule()
    {
#ifdef _OPENMP
        static const bool done = [] {
            if ( !std::getenv("OMP_SCHEDULE") ) {
                omp_set_schedule(omp_sched_guided, 0);
            }
            return true;
        } ();
        (void)done;
#endif
    }

    ThreadPrivateVector(FloatArray &answer, FloatArray *norms) : answer(answer), norms(norms)
    {
        setDefaultLoopSchedule();
#ifdef _OPENMP
        // Inside an enclosing parallel region the caller is responsible for the synchronization,
        // the receiver then assembles directly (as before).
        int n = omp_in_parallel() ? 1 : omp_get_max_threads();
        if ( n > 1 ) {
            parts.resize(n);
            if ( norms ) {
                normParts.resize(n);
            }
        }
#endif
    }

    /// Number of threads the parallel region should use.
    int giveNumberOfThreads() const { return parts.empty() ? 1 : (int)parts.size(); }

    /**
     * Returns the vector the calling thread assembles to. The private copy is allocated and zeroed
     * by the thread itself on the first call (first-touch placement of memory on NUMA machines).
     */
    FloatArray &local()
    {
#ifdef _OPENMP
        if ( !parts.empty() ) {
            FloatArray &p = parts [ omp_get_thread_num() ];
            if ( p.giveSize() != answer.giveSize() ) {
                p.resize( answer.giveSize() );
                p.zero();
            }
            return p;
        }
#endif
        return answer;
    }

    /// Returns the vector of squared norms the calling thread assembles to (nullptr if not requested).
    FloatArray *localNorms()
    {
#ifdef _OPENMP
        if ( norms && !normParts.empty() ) {
            FloatArray &p = normParts [ omp_get_thread_num() ];
            if ( p.giveSize() != norms->giveSize() ) {
                p.resize( norms->giveSize() );
                p.zero();
            }
            return & p;
        }
#endif
        return norms;
    }

    /**
     * Adds the private copies to the global vectors (in parallel over the vector entries) and frees
     * them. Must be called after the parallel region.
     */
    void reduce()
    {
        if ( parts.empty() ) {
            return;
        }
        // threads which did not take part in the region (dynamic team size) have empty copies
        std::vector< const double * >src;
        for ( auto &p : parts ) {
            if ( p.giveSize() == answer.giveSize() && p.giveSize() > 0 ) {
                src.push_back( p.data() );
            }
        }
        const int size = answer.giveSize();
        const int nsrc = (int)src.size();
        double *dst = answer.data();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static) num_threads(giveNumberOfThreads())
#endif
        for ( int j = 0; j < size; ++j ) {
            double s = 0.;
            for ( int t = 0; t < nsrc; ++t ) {
                s += src [ t ] [ j ];
            }
            dst [ j ] += s;
        }
        if ( norms ) {
            for ( auto &p : normParts ) {
                if ( p.giveSize() == norms->giveSize() ) {
                    norms->add(p);
                }
            }
        }
        parts.clear();
        normParts.clear();
    }
};
} // end namespace oofem
#endif // threadprivatevector_h
