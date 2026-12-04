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

#include "perfscope.h"

#ifdef __PERF_SCOPES

 #include "logger.h"

 #include <cstdio>
 #include <cstdlib>
 #include <map>
 #include <mutex>
 #include <string>

namespace oofem {
namespace perf {
namespace {
/// Accumulated statistics of one named scope.
struct Entry {
    double seconds = 0.;
    long calls = 0;
};

/**
 * The registry is a function-local static so that it is constructed on first use, independently
 * of the static initialization order of the translation units recording into it.
 * Ordered map: the report lists the scopes sorted by name, which groups them by their prefix
 * ("asm.*", "nr.*", ...).
 */
std :: map< std :: string, Entry > &registry()
{
    static std :: map< std :: string, Entry > r;
    return r;
}

std :: mutex &registryMutex()
{
    static std :: mutex m;
    return m;
}
} // end anonymous namespace


void record(const char *name, double seconds)
{
    std :: lock_guard< std :: mutex > lock( registryMutex() );
    Entry &e = registry() [ name ];
    e.seconds += seconds;
    e.calls++;
}


void reset()
{
    std :: lock_guard< std :: mutex > lock( registryMutex() );
    registry().clear();
}


void report()
{
    std :: lock_guard< std :: mutex > lock( registryMutex() );
    const char *fileName = std :: getenv("OOFEM_PERF_JSON");
    if ( fileName && fileName [ 0 ] ) {
        // machine readable output for tools/bench/run_bench.py:
        // {"scopes": {"name": {"seconds": s, "calls": n}, ...}}
        FILE *f = std :: fopen(fileName, "w");
        if ( !f ) {
            OOFEM_LOG_WARNING("perf: cannot open %s for writing\n", fileName);
            return;
        }
        std :: fprintf(f, "{\"scopes\": {");
        bool first = true;
        for ( const auto &[ name, e ] : registry() ) {
            std :: fprintf(f, "%s\n  \"%s\": {\"seconds\": %.9e, \"calls\": %ld}", first ? "" : ",", name.c_str(), e.seconds, e.calls);
            first = false;
        }
        std :: fprintf(f, "\n}}\n");
        std :: fclose(f);
    } else {
        OOFEM_LOG_FORCED("\nPerformance scopes (inclusive wall-clock time):\n");
        OOFEM_LOG_FORCED("%-40s %12s %10s %14s\n", "scope", "time [s]", "calls", "time/call [s]");
        for ( const auto &[ name, e ] : registry() ) {
            OOFEM_LOG_FORCED("%-40s %12.4f %10ld %14.4e\n", name.c_str(), e.seconds, e.calls, e.calls ? e.seconds / e.calls : 0.);
        }
    }
}
} // end namespace perf
} // end namespace oofem

#endif // __PERF_SCOPES
