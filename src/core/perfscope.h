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

#ifndef perfscope_h
#define perfscope_h

/**
 * @file perfscope.h
 * Lightweight instrumentation of coarse computational phases (assembly, linear solve, ...).
 *
 * The macro OOFEM_PERF_SCOPE("name") placed at the beginning of a block measures the wall-clock
 * time spent in that block and accumulates it (together with the number of calls) under the given
 * name. Accumulated values are reported by OOFEM_PERF_REPORT(), which is called at the end of the
 * analysis (EngngModel::terminateAnalysis): either into the log, or, if the environment variable
 * OOFEM_PERF_JSON is set, into a JSON file of that name (used by the benchmark scripts in tools/bench).
 *
 * The instrumentation is compiled only when the CMake option USE_PERF_SCOPES is on (it defines
 * __PERF_SCOPES); otherwise the macros expand to nothing and have no run-time cost.
 *
 * Times are inclusive (nested scopes are also counted in their parents). Scopes are meant for
 * serial, coarse-grained code (per assembly, per solve), not for per-element or per-integration
 * point code: accumulation is protected by a mutex, so scopes are thread-safe, but a scope entered
 * by several threads at once sums the times of all threads.
 *
 * With GCC or Clang on non-Windows platforms, the global operator new is replaced by a counting one
 * (OOFEM_PERF_COUNT_ALLOCS), and every scope also records the number of allocations made in it by
 * all threads (allocations per integration point on the hot paths). Every thread counts into its own
 * slot, so that the counting does not serialize the threads; the counts are summed at the boundaries
 * of the scopes, which are entered outside of parallel regions.
 */

#include "oofemenv.h"

#ifdef __PERF_SCOPES

 #include <chrono>

 #if ( defined(__GNUC__) || defined(__clang__) ) && !defined(_WIN32)
  #define OOFEM_PERF_COUNT_ALLOCS
 #endif

namespace oofem {
namespace perf {
/// Adds the time and the number of allocations of one call of the named scope to the accumulated statistics.
OOFEM_EXPORT void record(const char *name, double seconds, long allocs = 0);
/// The number of allocations (operator new) made so far by all threads; 0 if not counted (see OOFEM_PERF_COUNT_ALLOCS).
OOFEM_EXPORT long allocations();
/// Reports the accumulated statistics (to the log or to the file given by OOFEM_PERF_JSON).
OOFEM_EXPORT void report();
/// Clears the accumulated statistics.
OOFEM_EXPORT void reset();

/**
 * RAII timer: measures the wall-clock time between its construction and destruction
 * and records it under the given name. The name must be a string literal (it is stored by pointer).
 */
class Scope
{
    using Clock = std :: chrono :: steady_clock;
    const char *name;
    long allocStart;
    Clock :: time_point start;

public:
    explicit Scope(const char *n) : name(n), allocStart( allocations() ), start(Clock :: now()) { }
    ~Scope() {
        double seconds = std :: chrono :: duration< double >(Clock :: now() - start).count();
        record(name, seconds, allocations() - allocStart);
    }
    Scope(const Scope &) = delete;
    Scope &operator=(const Scope &) = delete;
};
} // end namespace perf
} // end namespace oofem

 #define OOFEM_PERF_CONCAT_(a, b) a ## b
 #define OOFEM_PERF_CONCAT(a, b) OOFEM_PERF_CONCAT_(a, b)
/// Measures the time spent in the enclosing block under the given name.
 #define OOFEM_PERF_SCOPE(name) ::oofem::perf::Scope OOFEM_PERF_CONCAT(oofem_perf_scope_, __LINE__)(name)
/// Reports the accumulated times of all scopes.
 #define OOFEM_PERF_REPORT() ::oofem::perf::report()

#else

 #define OOFEM_PERF_SCOPE(name) ( ( void ) 0 )
 #define OOFEM_PERF_REPORT() ( ( void ) 0 )

#endif // __PERF_SCOPES

#endif // perfscope_h
