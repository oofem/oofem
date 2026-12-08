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

#include "mpm.h"
#include <atomic>
#include "interpolationcatalogue.h"
#include "engngm.h"
#include "crosssection.h"
#include "material.h"
#include "internalstatetype.h"
#include "dofiditem.h"
#include "unknownnumberingscheme.h"
#include <algorithm>
#include <deque>

namespace oofem {

void
Variable::initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    // read variable name
    IR_GIVE_FIELD(ir, this->name, "name");
    // read interpolation type
    std::string iname;
    IR_GIVE_FIELD(ir, iname, "interpolation");
    // get corresponding interpolation from catalogue
    this->interpolation = interpolationCatalogue.getInterpolationByName(iname);
    
    // read variable type
    ir->giveField(this->type,"type");
    // read quantity
    ir->giveField(this->q,"quantity");
    // read variable size
    IR_GIVE_FIELD(ir, this->size, "size");
    // read dofs
    // IR_GIVE_FIELD(ir, this->dofIDs, "dofs");
    IR_GIVE_ENUM_ARRAY_FIELD(ir, this->dofIDs, "dofs", DofIDItem);
    // Optionally, the unknown field this one is the test (weighting) function of. A deck declares
    // each unknown together with its weighting function and the two records differ only by name --
    // they may even carry different interpolations, which is what a non-symmetric
    // (Petrov-Galerkin) formulation looks like. Saying so here is what lets the assembly tell them
    // apart, which matters because nodal unknowns must be read through the unknown field's
    // interpolation rather than its weighting function's. Resolved to dualVar once all variables
    // are known, see EngngModel::instanciateMPM.
    IR_GIVE_OPTIONAL_FIELD(ir, this->dualVarName, "dualto");
}


/**
 * What a dof id conventionally denotes. Used only to sanity-check a Variable's declaration: the
 * field a variable represents and the dof ids it occupies are independent declarations now, and
 * nothing else would notice them contradicting each other.
 */
static FieldType __conventionalFieldOfDof(DofIDItem id)
{
    switch ( id ) {
    case D_u: case D_v: case D_w:   return FT_Displacements;
    case V_u: case V_v: case V_w:   return FT_Velocity;
    case T_f:                       return FT_Temperature;
    case P_f:                       return FT_Pressure;
    case P_f2:                      return FT_Pressure2;
    case C_1:                       return FT_Concentration1;
    case C_2:                       return FT_Concentration2;
    default:                        return FT_Unknown;
    }
}


void
Variable::postInitialize(EngngModel *problem)
{
    // The field a variable represents and the dofs it lives on are declared separately, so they
    // can disagree. A deck is free to store a field on an unconventional dof -- that freedom is
    // why the field is named rather than inferred -- but a disagreement is far more often a
    // mistake, and one that otherwise surfaces much later and much less clearly.
    if ( !this->dofIDs.isEmpty() ) {
        FieldType conventional = __conventionalFieldOfDof( (DofIDItem) this->dofIDs.at(1) );
        if ( conventional != FT_Unknown && conventional != this->q ) {
            OOFEM_WARNING( "MPM variable '%s' is declared as the %s field but occupies dof %s, which "
                           "conventionally carries %s; check the 'quantity' attribute",
                           this->name.c_str(), __FieldTypeToString(this->q),
                           __DofIDItemToString( (DofIDItem) this->dofIDs.at(1) ),
                           __FieldTypeToString(conventional) );
        }
    }

    if ( this->dualVarName.empty() ) {
        return;
    }
    const Variable *dual = problem->giveVariableByName(this->dualVarName);
    if ( dual == this ) {
        OOFEM_ERROR("MPM variable '%s' is declared dual to itself", this->name.c_str());
    }
    // dualVar is non-const by declaration; the lookup hands out a const pointer.
    this->dualVar = const_cast< Variable * >( dual );
}

void
Term::evaluate_lin_add(FloatMatrix &answer, double factor, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    // generic version through the full matrix of evaluate_lin
    FloatMatrix contrib;
    this->evaluate_lin(contrib, cell, gp, tStep);
    answer.add(factor, contrib);
}

void
Term::initializeFrom(const std::shared_ptr<InputRecord> &ir, EngngModel* problem)
{
    // read field and test field ids (names)
    std::string name;
    IR_GIVE_FIELD(ir, name, "variable");
    this->field = problem->giveVariableByName(name);
    IR_GIVE_FIELD(ir, name, "testvariable");
    this->testField = problem->giveVariableByName(name);
    IR_GIVE_FIELD(ir, this->mode, "mmode");
}


namespace {
/**
 * dN/dx and the volume measure kept per thread for the element evaluation in progress (see MPElement::evaldNdx with an
 * integration point and MPElement::computeVolumeAround): tables of slots, indexed by the point number, per
 * (interpolation, integration rule) and per integration rule. The tables are reused for the next element; deques keep
 * the dN/dx slots in place when they grow, so references to them stay valid.
 */
struct GeometryMemo {
    struct DNdxTable {
        const FEInterpolation *interpol = nullptr;
        const IntegrationRule *rule = nullptr;
        std::deque< FloatMatrix > dndx;
        std::vector< char > valid;
    };
    struct VolumeTable {
        const IntegrationRule *rule = nullptr;
        std::vector< double > dV;
        std::vector< char > valid;
    };
    const MPElement *element = nullptr;
    unsigned long epoch = 0;
    std::deque< DNdxTable > dndxTables;
    std::size_t dndxUsed = 0; // tables assigned in the current evaluation
    std::vector< VolumeTable > volumeTables;
    std::size_t volumeUsed = 0;
    /// Starts using the tables for given evaluation of element, unless they already are.
    void prepare(const MPElement *e, unsigned long ep) {
        if ( element != e || epoch != ep ) {
            element = e;
            epoch = ep;
            dndxUsed = 0;
            volumeUsed = 0;
        }
    }
};
thread_local GeometryMemo threadGeometryMemo;

/**
 * The unknown vectors gathered in the evaluation scopes of a thread (see MPElement::findGathered): entries [0, used)
 * are those of the open scopes; the ones beyond keep their arrays, reused by the next ones.
 */
struct GatherMemo {
    struct Entry {
        const MPElement *element;
        const Variable *field;
        ValueModeType mode;
        TimeStep *tstep;
        FloatArray values;
    };
    std::vector< Entry > entries;
    std::size_t used = 0;
};
thread_local GatherMemo threadGatherMemo;

/// Counts the state pushes (see MPElement::beginStatePush).
std::atomic< unsigned long > statePushCounter { 1 };
thread_local unsigned long lastEvaluationEpoch = 0;
} // end anonymous namespace


bool
MPElement::findGathered(FloatArray &answer, const Variable *field, ValueModeType mode, TimeStep *tstep) const
{
    const GatherMemo &memo = threadGatherMemo;
    for ( std::size_t i = this->gatherMemoStart; i < memo.used; i++ ) {
        const GatherMemo::Entry &e = memo.entries [ i ];
        if ( e.element == this && e.field == field && e.mode == mode && e.tstep == tstep ) {
            answer = e.values;
            return true;
        }
    }
    return false;
}


void
MPElement::storeGathered(const FloatArray &values, const Variable *field, ValueModeType mode, TimeStep *tstep) const
{
    GatherMemo &memo = threadGatherMemo;
    if ( memo.used == memo.entries.size() ) {
        memo.entries.emplace_back();
    }
    GatherMemo::Entry &e = memo.entries [ memo.used++ ];
    e.element = this;
    e.field = field;
    e.mode = mode;
    e.tstep = tstep;
    e.values = values; // into the array of an earlier entry: no allocation once the pool has grown
}


void
MPElement::beginStatePush()
{
    statePushCounter.fetch_add(1, std::memory_order_relaxed);
}


std::size_t
MPElement::gatherMemoMark()
{
    return threadGatherMemo.used;
}


void
MPElement::gatherMemoRelease(std::size_t mark)
{
    threadGatherMemo.used = mark;
}


unsigned long
MPElement::newEvaluationEpoch()
{
    return ++lastEvaluationEpoch;
}


const FloatMatrix &
MPElement::evaldNdx(const FEInterpolation *interpol, GaussPoint *gp) const
{
    GeometryMemo &memo = threadGeometryMemo;
    memo.prepare(this, this->evaluationEpoch);
    const IntegrationRule *rule = gp->giveIntegrationRule();
    GeometryMemo::DNdxTable *table = nullptr;
    for ( std::size_t i = 0; i < memo.dndxUsed; i++ ) {
        if ( memo.dndxTables [ i ].interpol == interpol && memo.dndxTables [ i ].rule == rule ) {
            table = & memo.dndxTables [ i ];
            break;
        }
    }
    if ( !table ) {
        if ( memo.dndxUsed == memo.dndxTables.size() ) {
            memo.dndxTables.emplace_back();
        }
        table = & memo.dndxTables [ memo.dndxUsed++ ];
        table->interpol = interpol;
        table->rule = rule;
        std::fill(table->valid.begin(), table->valid.end(), 0);
    }
    std::size_t index = gp->giveNumber() - 1;
    if ( index >= table->dndx.size() ) {
        table->dndx.resize(index + 1);
        table->valid.resize(index + 1, 0);
    }
    FloatMatrix &slot = table->dndx [ index ];
    if ( !table->valid [ index ] ) {
        computeDNdx(slot, interpol, *this, this, gp->giveNaturalCoordinates());
        // reused only within a scope and for the receiver's own rules, see reusesSlotsOf
        table->valid [ index ] = this->reusesSlotsOf(rule);
    }
    return slot;
}


bool
MPElement::reusesSlotsOf(const IntegrationRule *rule) const
{
    // Only within an evaluation scope (outside, nothing marks the end of an evaluation) and for the receiver's own
    // integration rules, which persist during the evaluation: the address of a temporary (e.g. boundary) rule may be
    // taken by another one with different points.
    if ( this->evaluationDepth == 0 ) {
        return false;
    }
    for ( const auto &ir : this->integrationRulesArray ) {
        if ( ir.get() == rule ) {
            return true;
        }
    }
    return false;
}


double
MPElement::computeVolumeAround(GaussPoint *igp)
{
    // kept per thread per (integration rule, point), like dN/dx (see evaldNdx), so that the terms of one element
    // evaluation integrated with the same points share it
    GeometryMemo &memo = threadGeometryMemo;
    memo.prepare(this, this->evaluationEpoch);
    const IntegrationRule *rule = igp->giveIntegrationRule();
    GeometryMemo::VolumeTable *table = nullptr;
    for ( std::size_t i = 0; i < memo.volumeUsed; i++ ) {
        if ( memo.volumeTables [ i ].rule == rule ) {
            table = & memo.volumeTables [ i ];
            break;
        }
    }
    if ( !table ) {
        if ( memo.volumeUsed == memo.volumeTables.size() ) {
            memo.volumeTables.emplace_back();
        }
        table = & memo.volumeTables [ memo.volumeUsed++ ];
        table->rule = rule;
        std::fill(table->valid.begin(), table->valid.end(), 0);
    }
    std::size_t index = igp->giveNumber() - 1;
    if ( index >= table->dV.size() ) {
        table->dV.resize(index + 1);
        table->valid.resize(index + 1, 0);
    }
    if ( !table->valid [ index ] ) {
        table->dV [ index ] = igp->giveWeight() * this->getGeometryInterpolation()->giveTransformationJacobian(igp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );
        table->valid [ index ] = this->reusesSlotsOf(rule);
    }
    return table->dV [ index ];
}


void
MPElement::computeDNdx(FloatMatrix &answer, const FEInterpolation *interpol, const Element &cell, const MPElement *mpcell, const FloatArray &lcoords)
{
    FEIElementGeometryWrapper cellgeo(&cell);
    if ( !mpcell || !mpcell->hasHigherOrderGeometry() || interpol->giveInterpolationOrder() == 0 ) {
        interpol->evaldNdx(answer, lcoords, cellgeo);
        return;
    }

    // derivatives with respect to the local coordinates, mapped by the Jacobian of the cell geometry
    FloatMatrix dn, dg;
    interpol->evaldNdxi(dn, lcoords, cellgeo);
    mpcell->getGeometryInterpolation()->evaldNdxi(dg, lcoords, cellgeo);
    int n = dn.giveNumberOfRows(), nlocal = dg.giveNumberOfColumns();
    if ( nlocal == 1 ) {
        // a line in the xy plane: derivatives along the line, resolved into x and y (as the line
        // interpolations do)
        double tx = 0., ty = 0.;
        for ( int i = 1; i <= dg.giveNumberOfRows(); i++ ) {
            const auto &x = cellgeo.giveVertexCoordinates(i);
            tx += dg.at(i, 1) * x.at(1);
            ty += dg.at(i, 1) * x.at(2);
        }
        double j = sqrt(tx * tx + ty * ty);
        answer.resize(n, 2);
        for ( int i = 1; i <= n; i++ ) {
            answer.at(i, 1) = dn.at(i, 1) / j * tx / j;
            answer.at(i, 2) = dn.at(i, 1) / j * ty / j;
        }
    } else if ( nlocal == 2 ) {
        // a cell in the xy plane: jac(a, b) = dx_b/dxi_a
        FloatMatrix jac(2, 2), inv;
        jac.zero();
        for ( int i = 1; i <= dg.giveNumberOfRows(); i++ ) {
            const auto &x = cellgeo.giveVertexCoordinates(i);
            for ( int a = 1; a <= 2; a++ ) {
                for ( int b = 1; b <= 2; b++ ) {
                    jac.at(a, b) += dg.at(i, a) * x.at(b);
                }
            }
        }
        // dN/dx_b = sum_a dN/dxi_a dxi_a/dx_b, dxi_a/dx_b = inv(jac)(b, a)
        inv.beInverseOf(jac);
        answer.beProductTOf(dn, inv);
    } else {
        OOFEM_ERROR("higher order geometry of %d-dimensional cells not supported", nlocal);
    }
}


void
MPElement::computeGradSymMatrixAt(FloatMatrix &answer, const Variable *v, GaussPoint *gp) const
{
    const FEInterpolation *interpol = v->interpolation;
    const MaterialMode mmode = gp->giveMaterialMode();
    const int nnodes = interpol->giveNumberOfNodes( this->giveGeometryType() );
    const int ndofs = v->size;

    // matrix of shape function derivatives; entry (i,j) is dNi/dxj (kept per thread, see evaldNdx)
    const FloatMatrix &dndx = this->evaldNdx(interpol, gp);

    if ( ( mmode == _3dUP ) || ( mmode == _3dUPV ) || ( mmode == _3dMat ) ) {
        answer.resize(6, nnodes * ndofs);
        answer.zero();
        for ( int i = 0; i < nnodes; i++ ) {
            answer(0, i * ndofs + 0) = dndx(i, 0);
            answer(1, i * ndofs + 1) = dndx(i, 1);
            answer(2, i * ndofs + 2) = dndx(i, 2);

            answer(3, i * ndofs + 1) = dndx(i, 2);
            answer(3, i * ndofs + 2) = dndx(i, 1);

            answer(4, i * ndofs + 0) = dndx(i, 2);
            answer(4, i * ndofs + 2) = dndx(i, 0);

            answer(5, i * ndofs + 0) = dndx(i, 1);
            answer(5, i * ndofs + 1) = dndx(i, 0);
        }
    } else if ( ( mmode == _2dUP ) || ( mmode == _2dUPV ) ) {
        answer.resize(6, nnodes * ndofs);
        answer.zero();
        for ( int i = 0; i < nnodes; i++ ) {
            answer(0, i * ndofs + 0) = dndx(i, 0);
            answer(1, i * ndofs + 1) = dndx(i, 1);

            answer(5, i * ndofs + 0) = dndx(i, 1);
            answer(5, i * ndofs + 1) = dndx(i, 0);
        }
    } else if ( mmode == _PlaneStress ) {
        answer.resize(3, nnodes * ndofs);
        answer.zero();
        for ( int i = 0; i < nnodes; i++ ) {
            answer(0, i * ndofs + 0) = dndx(i, 0);
            answer(1, i * ndofs + 1) = dndx(i, 1);

            answer(2, i * ndofs + 0) = dndx(i, 1);
            answer(2, i * ndofs + 1) = dndx(i, 0);
        }
    } else if ( mmode == _PlaneStrain ) {
        answer.resize(4, nnodes * ndofs);
        answer.zero();
        for ( int i = 0; i < nnodes; i++ ) {
            answer(0, i * ndofs + 0) = dndx(i, 0);
            answer(1, i * ndofs + 1) = dndx(i, 1);

            answer(3, i * ndofs + 0) = dndx(i, 1);
            answer(3, i * ndofs + 1) = dndx(i, 0);
        }
    } else if ( mmode == _1dUP ) {
        answer.resize(6, nnodes * ndofs);
        answer.zero();
        for ( int i = 0; i < nnodes; i++ ) {
            answer(0, i * ndofs + 0) = dndx(i, 0);
        }
    } else if ( mmode == _1dMat ) {
        answer.resize(1, nnodes * ndofs);
        answer.zero();
        for ( int i = 0; i < nnodes; i++ ) {
            answer(0, i * ndofs + 0) = dndx(i, 0);
        }
    } else {
        OOFEM_ERROR( "Unsupported material mode %s", __MaterialModeToString(mmode) );
    }
}


void
MPElement::computeGradMatrixAt(FloatMatrix &answer, const Variable *v, GaussPoint *gp) const
{
    if ( v->size != 1 ) {
        OOFEM_ERROR("gradient operator expects a scalar field variable (size=1), got size %d", v->size);
    }
    const FEInterpolation *interpol = v->interpolation;
    const MaterialMode mmode = gp->giveMaterialMode();

    const FloatMatrix &dndx = this->evaldNdx(interpol, gp);
    const int nnodes = interpol->giveNumberOfNodes( this->giveGeometryType() );
    const int nsd = 1 * mmodeIs1D(mmode) + 2 * mmodeIs2D(mmode) + 3 * mmodeIs3D(mmode);

    // One row per spatial direction. Note this is a plain transpose of dndx restricted to the
    // active directions; for nsd == 1 it degenerates to the single-row form.
    answer.resize(nsd, nnodes);
    answer.zero();
    for ( int i = 0; i < nnodes; i++ ) {
        for ( int j = 0; j < nsd; j++ ) {
            answer(j, i) = dndx(i, j);
        }
    }
}


void
MPElement::computeNMatrixAt(FloatMatrix &answer, const Variable *v, GaussPoint *gp) const
{
    FloatArray nvec;
    v->interpolation->evalN( nvec, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );
    answer.beNMatrixOf(nvec, v->size);
}


void
MPElement::computeDivMatrixAt(FloatMatrix &answer, const Variable *v, GaussPoint *gp) const
{
    const FEInterpolation *interpol = v->interpolation;
    const MaterialMode mmode = gp->giveMaterialMode();

    const FloatMatrix &dndx = this->evaldNdx(interpol, gp);
    const int nnodes = interpol->giveNumberOfNodes( this->giveGeometryType() );
    const int nsd = 1 * mmodeIs1D(mmode) + 2 * mmodeIs2D(mmode) + 3 * mmodeIs3D(mmode);

    answer.resize(1, nnodes * v->size);
    answer.zero();
    for ( int i = 0; i < nnodes; i++ ) {
        for ( int j = 0; j < nsd; j++ ) {
            answer(0, i * v->size + j) = dndx(i, j);
        }
    }
}


void
MPElement::computeStateOperatorAt(FloatMatrix &answer, StateOperator op, const Variable *v, GaussPoint *gp) const
{
    switch ( op ) {
    case SO_Value:             this->computeNMatrixAt(answer, v, gp); break;
    case SO_Gradient:          this->computeGradMatrixAt(answer, v, gp); break;
    case SO_SymmetricGradient: this->computeGradSymMatrixAt(answer, v, gp); break;
    case SO_Divergence:        this->computeDivMatrixAt(answer, v, gp); break;
    default:
        OOFEM_ERROR( "unsupported state operator %s", __StateOperatorToString(op) );
    }
}


void
MPElement::applyStateOperatorAt(FloatArray &answer, StateOperator op, const Variable *v, GaussPoint *gp, const FloatArray &u) const
{
    // The operators of compute*MatrixAt applied directly to u: only their non-zero entries are visited,
    // accumulated row by row in the column order of the matrix-vector product, so the result is the same.
    const MaterialMode mmode = gp->giveMaterialMode();
    const int nd = v->size;
    const int nnodes = v->interpolation->giveNumberOfNodes( this->giveGeometryType() );
    const int nsd = 1 * mmodeIs1D(mmode) + 2 * mmodeIs2D(mmode) + 3 * mmodeIs3D(mmode);

    bool done = false;
    if ( u.giveSize() == nnodes * nd ) {
        if ( op == SO_Value ) {
            // N u: component k is sum_i N_i u_ik
            static thread_local FloatArray nvec; // per thread: no allocation per integration point
            v->interpolation->evalN( nvec, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );
            if ( nvec.giveSize() == nnodes ) {
                answer.resize(nd);
                for ( int k = 0; k < nd; k++ ) {
                    double sum = 0.;
                    for ( int i = 0; i < nnodes; i++ ) {
                        sum += nvec [ i ] * u [ i * nd + k ];
                    }
                    answer [ k ] = sum;
                }
                done = true;
            }
        } else {
            const FloatMatrix &dndx = this->evaldNdx(v->interpolation, gp);
            // derivative of component k along direction j, summed over the nodes
            auto du = [&](int k, int j) {
                double sum = 0.;
                for ( int i = 0; i < nnodes; i++ ) {
                    sum += dndx(i, j) * u [ i * nd + k ];
                }
                return sum;
            };
            // shear component (dk/dj + dl/di), summed node by node in the column order of the matrix
            auto shear = [&](int k, int j, int l, int m) {
                double sum = 0.;
                for ( int i = 0; i < nnodes; i++ ) {
                    if ( k < l ) {
                        sum += dndx(i, j) * u [ i * nd + k ];
                        sum += dndx(i, m) * u [ i * nd + l ];
                    } else {
                        sum += dndx(i, m) * u [ i * nd + l ];
                        sum += dndx(i, j) * u [ i * nd + k ];
                    }
                }
                return sum;
            };
            if ( op == SO_Gradient && nd == 1 ) {
                answer.resize(nsd);
                for ( int j = 0; j < nsd; j++ ) {
                    answer [ j ] = du(0, j);
                }
                done = true;
            } else if ( op == SO_Divergence && nd >= nsd ) {
                double sum = 0.;
                for ( int i = 0; i < nnodes; i++ ) {
                    for ( int j = 0; j < nsd; j++ ) {
                        sum += dndx(i, j) * u [ i * nd + j ];
                    }
                }
                answer.resize(1);
                answer [ 0 ] = sum;
                done = true;
            } else if ( op == SO_SymmetricGradient ) {
                // layouts of computeGradSymMatrixAt
                if ( ( mmode == _3dUP || mmode == _3dUPV || mmode == _3dMat ) && nd >= 3 ) {
                    answer.resize(6);
                    answer [ 0 ] = du(0, 0);
                    answer [ 1 ] = du(1, 1);
                    answer [ 2 ] = du(2, 2);
                    answer [ 3 ] = shear(1, 2, 2, 1);
                    answer [ 4 ] = shear(0, 2, 2, 0);
                    answer [ 5 ] = shear(0, 1, 1, 0);
                    done = true;
                } else if ( ( mmode == _2dUP || mmode == _2dUPV ) && nd >= 2 ) {
                    answer.resize(6);
                    answer.zero();
                    answer [ 0 ] = du(0, 0);
                    answer [ 1 ] = du(1, 1);
                    answer [ 5 ] = shear(0, 1, 1, 0);
                    done = true;
                } else if ( mmode == _PlaneStress && nd >= 2 ) {
                    answer.resize(3);
                    answer [ 0 ] = du(0, 0);
                    answer [ 1 ] = du(1, 1);
                    answer [ 2 ] = shear(0, 1, 1, 0);
                    done = true;
                } else if ( mmode == _PlaneStrain && nd >= 2 ) {
                    answer.resize(4);
                    answer.zero();
                    answer [ 0 ] = du(0, 0);
                    answer [ 1 ] = du(1, 1);
                    answer [ 3 ] = shear(0, 1, 1, 0);
                    done = true;
                } else if ( mmode == _1dUP ) {
                    answer.resize(6);
                    answer.zero();
                    answer [ 0 ] = du(0, 0);
                    done = true;
                } else if ( mmode == _1dMat ) {
                    answer.resize(1);
                    answer [ 0 ] = du(0, 0);
                    done = true;
                }
            }
        }
    }
    if ( !done ) {
        // anything else (and the error checks of the operators) through the operator matrix
        FloatMatrix opm;
        this->computeStateOperatorAt(opm, op, v, gp);
        answer.beProductOf(opm, u);
    }
}


void
MPElement::registerStateVariable(const Variable *v)
{
    if ( v == nullptr ) {
        return;
    }

    auto existing = this->stateVariables.find( (int) v->q );
    if ( existing != this->stateVariables.end() && existing->second != v ) {
        // Two distinct unknown fields claim to be the same physical field on this one cell, so
        // there is no single answer to where that field's state comes from here. (Different cells
        // having different sources is fine and expected -- that is the multi-material case, and
        // test functions never get here.)
        OOFEM_ERROR( "on element %d the field %s is supplied by more than one unknown variable "
                     "('%s' and '%s'); cannot resolve the source unambiguously",
                     this->giveNumber(), __FieldTypeToString(v->q),
                     existing->second->name.c_str(), v->name.c_str() );
    }
    this->stateVariables [ (int) v->q ] = v;
}


void
MPElement::assembleStateVector(FloatArray &answer, const StateVariableLayout &layout, GaussPoint *gp, TimeStep *tStep)
{
    answer.clear();
    int offset = 1;
    // buffers reused by all entries of the layout and, per thread, by all integration points
    static thread_local FloatArray u, contribution;

    for ( const StateVariableSpec &spec : layout ) {
        const Variable *v = this->giveStateVariableSource(spec.field);
        if ( v == nullptr ) {
            OOFEM_ERROR( "no unknown variable supplies the %s field that the material requires on "
                         "element %d", __FieldTypeToString(spec.field), this->giveNumber() );
        }

        this->getUnknownVector(u, v, spec.mode, tStep);
        // operator applied directly, without forming its (mostly zero) matrix
        this->applyStateOperatorAt(contribution, spec.op, v, gp, u);
        answer.copySubVector(contribution, offset);
        offset += contribution.giveSize();
    }
}


void
MPElement::updateTempState(TimeStep *tStep)
{
    if ( this->stateVariables.empty() ) {
        // No term registered a primary field here, so nothing participates in the push/pull
        // protocol on this cell.
        return;
    }

    static thread_local FloatArray state; // per thread: no allocation per element
    // the layout of the last material and mode, kept per thread within one push (beginStatePush; the same for all
    // the points, as a rule), so that the materials alive when it was asked are the ones asked
    static thread_local Material *layoutMat = nullptr;
    static thread_local MaterialMode layoutMode = _Unknown;
    static thread_local unsigned long layoutPush = 0;
    static thread_local StateVariableLayout layout;
    if ( layoutPush != statePushCounter.load(std::memory_order_relaxed) ) {
        layoutPush = statePushCounter.load(std::memory_order_relaxed);
        layoutMat = nullptr;
    }
    // assembleStateVector gathers the nodal unknowns of each field at every integration point; they are
    // the same for all of them, so they are gathered once for the whole sweep (see EvaluationScope)
    EvaluationScope evalScope(*this);

    for ( auto &iRule : this->integrationRulesArray ) {
        for ( GaussPoint *gp : *iRule ) {
            Material *mat = this->giveCrossSection()->giveMaterial(gp);
            if ( mat != layoutMat || gp->giveMaterialMode() != layoutMode ) {
                layout = mat->giveStateVariableIDs( gp->giveMaterialMode() );
                layoutMat = mat;
                layoutMode = gp->giveMaterialMode();
            }
            if ( layout.empty() ) {
                // material does not participate in the push/pull protocol
                continue;
            }

            // The declared layout is what the material can consume; this cell supplies whatever
            // fields act on it. If it cannot supply all of them the material is not being driven
            // in that role here -- a thermo-mechanical material used for the thermal sub-problem
            // alone has no displacement field, and a material record may sit on a cell whose terms
            // only ever ask for hardwired constants. Skip rather than push a partial state, which
            // would be positionally ambiguous and corrupt the cache.
            //
            // This is not silent: a query that does need the cached value finds it unset and says
            // so (see e.g. StructuralMaterial::giveCharacteristicVector).
            bool complete = true;
            for ( const StateVariableSpec &spec : layout ) {
                if ( this->giveStateVariableSource(spec.field) == nullptr ) {
                    complete = false;
                    break;
                }
            }
            if ( !complete ) {
                continue;
            }

            this->assembleStateVector(state, layout, gp, tStep);
            mat->updateTempState(state, gp, tStep);
        }
    }
}


void
MPElement::assembleResidualNorms(FloatArray &answer, const FloatArray &dofScale, TimeStep *tStep)
{
    FloatArray r;
    IntArray loc, dofids;
    this->giveCharacteristicVector(r, MPM_InternalResidual, VM_Total, tStep);
    this->giveLocationArray(loc, EModelDefaultEquationNumbering(), & dofids);
    for ( int i = 1; i <= dofids.giveSize(); i++ ) {
        if ( dofids.at(i) <= dofScale.giveSize() ) {
            r.at(i) *= dofScale.at( dofids.at(i) );
        }
    }
    answer.assembleSquared(r, dofids);
}


} // end namespace oofem

