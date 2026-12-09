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
#include "integral.h"
#include "mpm.h"
#include "set.h"
#include "intarray.h"
#include "domain.h"
#include "sparsemtrx.h"
#include "engngm.h"
#include "dof.h"
#include "connectivitytable.h"
#include "threadprivatevector.h"
#include "unknownnumberingscheme.h"
#include "perfscope.h"
#include "material.h"

#include <algorithm>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace oofem {

namespace {
/**
 * The elements of a group of integrals (see Integral::groupByElement) and their colouring for the lock-free
 * assembly of matrices, kept for a group (its integrals in order), a numbering scheme (location cache slot) and an
 * equation numbering (Dof::giveNumberingEpoch). The colouring is built when first needed.
 */
struct GroupLayout {
    std::vector< const Integral * > integrals;
    int slot = -1;
    long epoch = -1;
    std::vector< std::pair< Element*, std::vector<int> > > elements;
    /// Whether the elements are evaluated in parallel (see concurrentEvaluation).
    bool concurrent = true;
    bool colored = false;
    /// Indices into elements of each colour.
    std::vector< IntArray > colors;
};

/**
 * Whether the elements can be evaluated in parallel with a gain: not if any material of their domains is evaluated
 * under a lock (Material::supportsConcurrentEvaluation, the python materials), whose evaluations from several
 * threads only contend for it, many times slower than serial ones.
 */
bool concurrentEvaluation(const std::vector< std::pair< Element*, std::vector<int> > > &elements)
{
    Domain *checked = nullptr;
    for ( const auto &el : elements ) {
        Domain *d = el.first->giveDomain();
        if ( d != checked ) {
            for ( int i = 1; i <= d->giveNumberOfMaterialModels(); i++ ) {
                if ( !d->giveMaterial(i)->supportsConcurrentEvaluation() ) {
                    return false;
                }
            }
            checked = d;
        }
    }
    return true;
}

/// The layouts of the groups assembled so far (a model has a few: its lhs, rhs, residual groups).
std::vector< GroupLayout > groupLayouts;

/**
 * The layout of a group (see GroupLayout), built or rebuilt if needed; nullptr if the scheme has no location cache
 * slot (a custom numbering, which may change without notice). Called outside of parallel regions.
 */
GroupLayout *giveGroupLayout(const std::vector< Integral::GroupMember > &group, const UnknownNumberingScheme &s)
{
    int slot = s.giveLocationCacheSlot();
    if ( slot < 0 ) {
        return nullptr;
    }
    std::vector< const Integral * > integrals;
    for ( const auto &m : group ) {
        integrals.push_back(m.integral);
    }
    long epoch = Dof :: giveNumberingEpoch();
    for ( auto &l : groupLayouts ) {
        if ( l.slot == slot && l.integrals == integrals ) {
            if ( l.epoch != epoch ) { // renumbered: the colours (from code numbers) are stale
                l.elements = Integral::groupByElement(group);
                l.concurrent = concurrentEvaluation(l.elements);
                l.colored = false;
                l.colors.clear();
                l.epoch = epoch;
            }
            return & l;
        }
    }
    // layouts of an older numbering would be rebuilt when used again, those of deleted models never are
    // (deleting their DOFs changed the epoch): dropped, so that the list does not grow with every model
    groupLayouts.erase(std::remove_if(groupLayouts.begin(), groupLayouts.end(),
                                      [epoch](const GroupLayout &l) { return l.epoch != epoch; }), groupLayouts.end());
    groupLayouts.push_back({ integrals, slot, epoch, Integral::groupByElement(group) });
    groupLayouts.back().concurrent = concurrentEvaluation(groupLayouts.back().elements);
    return & groupLayouts.back();
}

#ifdef _OPENMP // used by the coloured assembly only
/// Colours the elements of a layout by the code numbers (rows and columns) of all the members acting on them.
void colorGroupLayout(GroupLayout &l, const std::vector< Integral::GroupMember > &group, const UnknownNumberingScheme &s)
{
    std::vector< IntArray > locs( l.elements.size() );
    IntArray locr, locc;
    for ( std::size_t k = 0; k < l.elements.size(); k++ ) {
        // rows and columns: with a symmetric storage an entry (i,j) and (j,i) is the same
        for ( int m : l.elements [ k ].second ) {
            group [ m ].integral->getElementTermCodeNumbers(locr, locc, l.elements [ k ].first, *group [ m ].integral->term, s);
            locs [ k ].followedBy(locr);
            locs [ k ].followedBy(locc);
        }
    }
    l.colors = ConnectivityTable :: colorByEquations(locs);
    l.colored = true;
    OOFEM_LOG_DEBUG("Integral: assembly colouring of %d elements, %d colours\n", (int)l.elements.size(), (int)l.colors.size());
}
#endif
} // end anonymous namespace


void
Integral::assembleGroup_lhs (SparseMtrx& dest, const std::vector<GroupMember> &group, const UnknownNumberingScheme &s, TimeStep* tStep)
{
    OOFEM_PERF_SCOPE("asm.matrix");
    GroupLayout *layout = giveGroupLayout(group, s);
    std::vector< std::pair< Element*, std::vector<int> > > uncached;
    if ( !layout ) {
        uncached = groupByElement(group);
    }
    const auto &elements = layout ? layout->elements : uncached;
    int n = (int)elements.size();

#ifdef _OPENMP
    bool concurrent = layout ? layout->concurrent : concurrentEvaluation(elements);
    ThreadPrivateVector :: setDefaultLoopSchedule();
    if ( concurrent && layout && EngngModel :: useColoredAssembly(dest) ) {
        if ( !layout->colored ) {
            colorGroupLayout(*layout, group, s);
        }
        // the elements of a colour share no equation: scattered from several threads without a lock
        dest.beginConcurrentAssembly();
 #pragma omp parallel
        {
            IntArray locr, locc;
            FloatMatrix contrib;
            for ( const IntArray &color : layout->colors ) {
                int nc = color.giveSize();
 #pragma omp for schedule(runtime)
                for ( int k = 0; k < nc; k++ ) {
                    const auto &[elem, members] = elements [ color [ k ] ];
                    if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
                        MPElement::EvaluationScope evalScope(*e);
                        for ( int m : members ) {
                            if ( group [ m ].integral->computeElement_lhs(contrib, locr, locc, e, s, tStep, group [ m ].factor2) ) {
                                dest.assemble(locr, locc, contrib);
                            }
                        }
                    }
                }
            }
        }
        dest.endConcurrentAssembly();
        return;
    }

    // the elements evaluated in parallel, their contributions scattered under a lock
 #pragma omp parallel if ( concurrent )
    {
        IntArray locr, locc;
        FloatMatrix contrib;
 #pragma omp for schedule(runtime)
        for ( int k = 0; k < n; k++ ) {
            const auto &[elem, members] = elements [ k ];
            if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
                MPElement::EvaluationScope evalScope(*e);
                for ( int m : members ) {
                    if ( group [ m ].integral->computeElement_lhs(contrib, locr, locc, e, s, tStep, group [ m ].factor2) ) {
 #pragma omp critical (Integral_assembleGroup_lhs)
                        dest.assemble(locr, locc, contrib);
                    }
                }
            }
        }
    }
#else
    for ( int k = 0; k < n; k++ ) {
        const auto &[elem, members] = elements [ k ];
        if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
            MPElement::EvaluationScope evalScope(*e);
            for ( int m : members ) {
                group [ m ].integral->assembleElement_lhs(dest, e, s, tStep, group [ m ].factor2);
            }
        }
    }
#endif
}


void
Integral::assembleGroup_rhs (FloatArray& dest, const std::vector<GroupMember> &group, const UnknownNumberingScheme &s, TimeStep* tstep)
{
    OOFEM_PERF_SCOPE("asm.vector");
    GroupLayout *layout = giveGroupLayout(group, s);
    std::vector< std::pair< Element*, std::vector<int> > > uncached;
    if ( !layout ) {
        uncached = groupByElement(group);
    }
    const auto &elements = layout ? layout->elements : uncached;
    int n = (int)elements.size();

    // the vector of norms the members contribute to (the thread-private copies handle one)
    FloatArray *norms = nullptr;
    bool oneNorms = true;
    for ( const auto &m : group ) {
        if ( m.eNorms ) {
            if ( norms && m.eNorms != norms ) {
                oneNorms = false;
            }
            norms = m.eNorms;
        }
    }

    if ( !oneNorms || !( layout ? layout->concurrent : concurrentEvaluation(elements) ) ) {
        for ( int k = 0; k < n; k++ ) {
            const auto &[elem, members] = elements [ k ];
            if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
                MPElement::EvaluationScope evalScope(*e);
                for ( int m : members ) {
                    group [ m ].integral->assembleElement_rhs(dest, e, s, tstep, group [ m ].eNorms, group [ m ].factor2);
                }
            }
        }
        return;
    }

    // every thread assembles into its own copy of dest (and of the norms), summed by reduce()
    ThreadPrivateVector acc(dest, norms);
#ifdef _OPENMP
 #pragma omp parallel num_threads(acc.giveNumberOfThreads())
#endif
    {
        FloatArray &localDest = acc.local();
        FloatArray *localNorms = acc.localNorms();
#ifdef _OPENMP
 #pragma omp for schedule(runtime) nowait
#endif
        for ( int k = 0; k < n; k++ ) {
            const auto &[elem, members] = elements [ k ];
            if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
                MPElement::EvaluationScope evalScope(*e);
                for ( int m : members ) {
                    group [ m ].integral->assembleElement_rhs(localDest, e, s, tstep, group [ m ].eNorms ? localNorms : nullptr, group [ m ].factor2);
                }
            }
        }
    }
    acc.reduce();
}

void
Integral::initializeFrom (const std::shared_ptr<InputRecord> &ir, EngngModel *emodel) {
    int di;
    IR_GIVE_FIELD (ir, di, "domain");
    this->domain = emodel->giveDomain(di);
    int si;
    IR_GIVE_FIELD (ir, si, "set");
    this->setIndex  = si;
    this->set = nullptr; // be resolved in initialize
    int ti;
    IR_GIVE_FIELD (ir, ti, "term");
    this->term = emodel->giveTerm(ti);
    
    IR_GIVE_OPTIONAL_FIELD(ir, factor, "factor");
}
        

} // namespace oofem

