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

 #include <atomic>
 #include <cstdio>
 #include <cstdlib>
 #include <map>
 #include <mutex>
 #include <new>
 #include <string>

namespace oofem {
namespace perf {
namespace {
/// Accumulated statistics of one named scope.
struct Entry {
    double seconds = 0.;
    long calls = 0;
    long allocs = 0;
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


void record(const char *name, double seconds, long allocs)
{
    std :: lock_guard< std :: mutex > lock( registryMutex() );
    Entry &e = registry() [ name ];
    e.seconds += seconds;
    e.calls++;
    e.allocs += allocs;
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
        // {"scopes": {"name": {"seconds": s, "calls": n, "allocs": a}, ...}}
        FILE *f = std :: fopen(fileName, "w");
        if ( !f ) {
            OOFEM_LOG_WARNING("perf: cannot open %s for writing\n", fileName);
            return;
        }
        std :: fprintf(f, "{\"scopes\": {");
        bool first = true;
        for ( const auto &[ name, e ] : registry() ) {
            std :: fprintf(f, "%s\n  \"%s\": {\"seconds\": %.9e, \"calls\": %ld, \"allocs\": %ld}", first ? "" : ",", name.c_str(), e.seconds, e.calls, e.allocs);
            first = false;
        }
        std :: fprintf(f, "\n}}\n");
        std :: fclose(f);
    } else {
        OOFEM_LOG_FORCED("\nPerformance scopes (inclusive wall-clock time):\n");
        OOFEM_LOG_FORCED("%-40s %12s %10s %14s %14s\n", "scope", "time [s]", "calls", "time/call [s]", "allocs");
        for ( const auto &[ name, e ] : registry() ) {
            OOFEM_LOG_FORCED("%-40s %12.4f %10ld %14.4e %14ld\n", name.c_str(), e.seconds, e.calls, e.calls ? e.seconds / e.calls : 0., e.allocs);
        }
    }
}

 #ifdef OOFEM_PERF_COUNT_ALLOCS
namespace {
/**
 * The allocation counter of one thread, on its own cache line. Only its thread writes it (load and
 * store, no read-modify-write); allocations() reads all of them.
 */
struct alignas(64) ThreadAllocs {
    std :: atomic< long >n { 0 };
};

/**
 * The counters of the live threads. A fixed array of plain atomics: it needs no allocation (it is
 * used from within operator new) and no destruction (threads may allocate during the exit).
 */
constexpr int maxThreads = 1024;
std :: atomic< ThreadAllocs * >threadSlots [ maxThreads ];
/// Allocations of the threads that have exited, and of those beyond maxThreads.
std :: atomic< long >retiredAllocs { 0 };

thread_local ThreadAllocs threadAllocs;

/// Registers the counter of its thread on the first allocation, and retires it when the thread exits.
struct ThreadRegistration {
    int slot = -1;
    bool done = false;
    ~ThreadRegistration() {
        if ( slot >= 0 ) {
            retiredAllocs.fetch_add(threadAllocs.n.load(std :: memory_order_relaxed), std :: memory_order_relaxed);
            threadSlots [ slot ].store(nullptr, std :: memory_order_release);
        }
    }
};
thread_local ThreadRegistration threadRegistration;

inline void countAllocation()
{
    if ( !threadRegistration.done ) {
        threadRegistration.done = true; // first, as registering may allocate (thread exit handlers)
        for ( int i = 0; i < maxThreads; i++ ) {
            ThreadAllocs *expected = nullptr;
            if ( threadSlots [ i ].compare_exchange_strong(expected, & threadAllocs) ) {
                threadRegistration.slot = i;
                break;
            }
        }
    }
    if ( threadRegistration.slot >= 0 ) {
        threadAllocs.n.store(threadAllocs.n.load(std :: memory_order_relaxed) + 1, std :: memory_order_relaxed);
    } else {
        retiredAllocs.fetch_add(1, std :: memory_order_relaxed);
    }
}

void *countedAlloc(std :: size_t n)
{
    countAllocation();
    if ( n == 0 ) {
        n = 1;
    }
    for ( ;; ) {
        if ( void *p = std :: malloc(n) ) {
            return p;
        }
        std :: new_handler h = std :: get_new_handler();
        if ( !h ) {
            throw std :: bad_alloc();
        }
        h();
    }
}

void *countedAlignedAlloc(std :: size_t n, std :: align_val_t al)
{
    countAllocation();
    std :: size_t a = static_cast< std :: size_t >(al);
    if ( a < sizeof( void * ) ) {
        a = sizeof( void * );
    }
    if ( n == 0 ) {
        n = 1;
    }
    for ( ;; ) {
        void *p = nullptr;
        if ( posix_memalign(& p, a, n) == 0 ) {
            return p;
        }
        std :: new_handler h = std :: get_new_handler();
        if ( !h ) {
            throw std :: bad_alloc();
        }
        h();
    }
}
} // end anonymous namespace

long allocations()
{
    long sum = retiredAllocs.load(std :: memory_order_relaxed);
    for ( auto &s : threadSlots ) {
        if ( ThreadAllocs *t = s.load(std :: memory_order_acquire) ) {
            sum += t->n.load(std :: memory_order_relaxed);
        }
    }
    return sum;
}
 #else
long allocations() { return 0; }
 #endif // OOFEM_PERF_COUNT_ALLOCS
} // end namespace perf
} // end namespace oofem

 #ifdef OOFEM_PERF_COUNT_ALLOCS
// The replaceable global allocation functions (they replace those of the C++ library in the whole
// program), counting every allocation; memory comes from malloc and goes back to free.
void *operator new(std :: size_t n) { return oofem :: perf :: countedAlloc(n); }
void *operator new[](std :: size_t n) { return oofem :: perf :: countedAlloc(n); }
void *operator new(std :: size_t n, const std :: nothrow_t &) noexcept
{
    try { return oofem :: perf :: countedAlloc(n); } catch ( ... ) { return nullptr; }
}
void *operator new[](std :: size_t n, const std :: nothrow_t &) noexcept
{
    try { return oofem :: perf :: countedAlloc(n); } catch ( ... ) { return nullptr; }
}
void *operator new(std :: size_t n, std :: align_val_t a) { return oofem :: perf :: countedAlignedAlloc(n, a); }
void *operator new[](std :: size_t n, std :: align_val_t a) { return oofem :: perf :: countedAlignedAlloc(n, a); }
void *operator new(std :: size_t n, std :: align_val_t a, const std :: nothrow_t &) noexcept
{
    try { return oofem :: perf :: countedAlignedAlloc(n, a); } catch ( ... ) { return nullptr; }
}
void *operator new[](std :: size_t n, std :: align_val_t a, const std :: nothrow_t &) noexcept
{
    try { return oofem :: perf :: countedAlignedAlloc(n, a); } catch ( ... ) { return nullptr; }
}
void operator delete(void *p) noexcept { std :: free(p); }
void operator delete[](void *p) noexcept { std :: free(p); }
void operator delete(void *p, std :: size_t) noexcept { std :: free(p); }
void operator delete[](void *p, std :: size_t) noexcept { std :: free(p); }
void operator delete(void *p, const std :: nothrow_t &) noexcept { std :: free(p); }
void operator delete[](void *p, const std :: nothrow_t &) noexcept { std :: free(p); }
void operator delete(void *p, std :: align_val_t) noexcept { std :: free(p); }
void operator delete[](void *p, std :: align_val_t) noexcept { std :: free(p); }
void operator delete(void *p, std :: size_t, std :: align_val_t) noexcept { std :: free(p); }
void operator delete[](void *p, std :: size_t, std :: align_val_t) noexcept { std :: free(p); }
void operator delete(void *p, std :: align_val_t, const std :: nothrow_t &) noexcept { std :: free(p); }
void operator delete[](void *p, std :: align_val_t, const std :: nothrow_t &) noexcept { std :: free(p); }
 #endif // OOFEM_PERF_COUNT_ALLOCS

#endif // __PERF_SCOPES
