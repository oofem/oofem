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
#include "termlibrary3.h"
#include "termlibrary2.h"
#include "element.h"
#include "material.h"
#include "crosssection.h"

namespace oofem {


TMBTSigTerm::TMBTSigTerm (const Variable *testField, const Variable* unknownField, const Variable* temperatureField) : BTSigTerm(testField, unknownField), temperatureField(temperatureField) {}

// The temporaries of the evaluations at integration points are kept per thread (thread_local): they are resized
// to the same sizes at every point, without allocations.

void TMBTSigTerm::evaluate (FloatArray& answer, MPElement& cell, GaussPoint* gp, TimeStep* tstep) const  {
    static thread_local FloatArray eps, sig;
    static thread_local FloatMatrix B;
    // Only B is needed here; the generalized state was pushed to the material before this sweep,
    // so the stress is a cache read.
    this->computeTMgeneralizedStrain(eps, B, cell, gp, gp->giveMaterialMode(), tstep);
    cell.giveCrossSection()->giveMaterial(gp)->giveCharacteristicVector(sig, MatResponseMode::Stress, gp, tstep);
    answer.beTProductOf(B, sig);
}

void TMBTSigTerm::computeTMgeneralizedStrain (FloatArray& answer, FloatMatrix& B, MPElement& cell, GaussPoint* gp, MaterialMode mmode, TimeStep* tstep) const {
    const FloatArray &lcoords = gp->giveNaturalCoordinates();
    static thread_local FloatArray u, gradT, Bu, rt, Nt;
    cell.getUnknownVector(u, this->field, VM_TotalIntrinsic, tstep);
    this->grad(B, this->field, this->field->interpolation, cell, gp, mmode);
    Bu.beProductOf(B, u);

    cell.getUnknownVector(rt, temperatureField, VM_TotalIntrinsic, tstep);
    // matrix of derivatives, the member at i,j position contains value of dNi/dxj; through the cell like the other
    // gradients (per-thread slots, geometry of the cell)
    // evaluate temperature gradient at given point
    gradT.beTProductOf(cell.evaldNdx(this->temperatureField->interpolation, gp), rt);
    // evaluate temperature at given point
    this->temperatureField->interpolation->evalN(Nt, lcoords, FEIElementGeometryWrapper(&cell));
    double t = Nt.dotProduct(rt);
    // answer = {Bu, gradT, t}
    answer.resize(Bu.giveSize() + gradT.giveSize() + 1);
    int k = 0;
    for ( double v : Bu ) {
        answer [ k++ ] = v;
    }
    for ( double v : gradT ) {
        answer [ k++ ] = v;
    }
    answer [ k ] = t;
}

TMgNTfTerm::TMgNTfTerm (const Variable *testField, const Variable* unknownField, MatResponseMode lhsType, MatResponseMode rhsType) : gNTfTerm(testField, unknownField, lhsType, rhsType) {}
void TMgNTfTerm::evaluate (FloatArray& answer, MPElement& cell, GaussPoint* gp, TimeStep* tstep) const {
    // the material takes its state from the push before this sweep (the gradient and the temperature
    // computed here before were not used)
    static thread_local FloatArray fp;
    static thread_local FloatMatrix B;
    this->grad(B, this->field, this->field->interpolation, cell, gp);
    cell.giveCrossSection()->giveMaterial(gp)->giveCharacteristicVector(fp, rhsType, gp, tstep);
    answer.beTProductOf(B, fp);
}



BDalphaPiTerm::BDalphaPiTerm (const Variable *testField, const Variable* unknownField, ValueModeType m) : Term(testField, unknownField), m(m) {}


void BDalphaPiTerm::evaluate_lin (FloatMatrix& answer, MPElement& e, GaussPoint* gp, TimeStep* tstep) const {
    FloatMatrix D, alphaPi, B, DaPI, BDaPI;
    FloatArray Nt;
    // alphaPi term
    e.giveCrossSection()->giveMaterial(gp)->giveCharacteristicMatrix(D, Conductivity, gp, tstep);  // 3x3 in 3D
    // expand it 
    alphaPi.resize(6,1);
    alphaPi.zero();
    alphaPi(0,0) = -D(0,0);
    alphaPi(1,0) = -D(1,1);
    alphaPi(2,0) = -D(2,2);
    e.giveCrossSection()->giveMaterial(gp)->giveCharacteristicMatrix(D, TangentStiffness, gp, tstep);  // 3x3 in 3D
    evalB(B, this->testField, this->testField->interpolation, e, gp, gp->giveMaterialMode());
    this->field->interpolation->evalN(Nt, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));

    DaPI.beProductOf(D, alphaPi);
    BDaPI.beTProductOf(B,DaPI);
    FloatMatrix Ntm=FloatMatrix::fromArray(Nt, true);
    answer.beProductOf(BDaPI,Ntm);

}

void BDalphaPiTerm::evaluate_lin_add (FloatMatrix& answer, double factor, MPElement& e, GaussPoint* gp, TimeStep* tstep) const {
    // B^T D (-alpha Pi) N^T is the outer product of B^T D (-alpha Pi) and N: accumulated directly
    static thread_local FloatMatrix D, B;
    static thread_local FloatArray alphaPi, DaPI, BDaPI, Nt;
    e.giveCrossSection()->giveMaterial(gp)->giveCharacteristicMatrix(D, Conductivity, gp, tstep);  // 3x3 in 3D
    alphaPi.resize(6);
    alphaPi.zero();
    alphaPi(0) = -D(0,0);
    alphaPi(1) = -D(1,1);
    alphaPi(2) = -D(2,2);
    e.giveCrossSection()->giveMaterial(gp)->giveCharacteristicMatrix(D, TangentStiffness, gp, tstep);
    evalB(B, this->testField, this->testField->interpolation, e, gp, gp->giveMaterialMode());
    this->field->interpolation->evalN(Nt, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    DaPI.beProductOf(D, alphaPi);
    BDaPI.beTProductOf(B, DaPI);
    answer.plusDyadUnsym(BDaPI, Nt, factor);
}

void BDalphaPiTerm::evaluate (FloatArray& answer, MPElement& cell, GaussPoint* gp, TimeStep* tstep) const  {
    // this is a partial linearization of BtSigma term with respect to temperature
    // thus the residual (rhs) contribution should come from BtSigma term
    answer.resize(this->testField->interpolation->giveNumberOfNodes(cell.giveGeometryType())*this->testField->size);
    answer.zero();
}

void BDalphaPiTerm::getDimensions(Element& cell) const  {}
void BDalphaPiTerm::initializeCell(Element& cell) const  {}


BTdSigmadT::BTdSigmadT (const Variable *testField, const Variable* unknownField) : Term(testField, unknownField) {}


void BTdSigmadT::evaluate_lin (FloatMatrix& answer, MPElement& e, GaussPoint* gp, TimeStep* tstep) const {
    FloatMatrix D, B, DB;
    FloatArray Nt;
    // aplhaPi term
    e.giveCrossSection()->giveMaterial(gp)->giveCharacteristicMatrix(D, DSigmaDT, gp, tstep);
    this->field->interpolation->evalN(Nt, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    evalB(B, this->testField, this->testField->interpolation, e, gp, gp->giveMaterialMode());
    FloatMatrix Ntm=FloatMatrix::fromArray(Nt, true);
    DB.beProductOf(D, Ntm);
    //answer.plusProductSymmUpper(B, DB, 1.0);
    answer.beTProductOf(B,DB);
}

void BTdSigmadT::evaluate_lin_add (FloatMatrix& answer, double factor, MPElement& e, GaussPoint* gp, TimeStep* tstep) const {
    // dSigma/dT is a single column d, so B^T d N^T is the outer product of B^T d and N: accumulated directly
    static thread_local FloatMatrix D, B;
    static thread_local FloatArray d, Bd, Nt;
    e.giveCrossSection()->giveMaterial(gp)->giveCharacteristicMatrix(D, DSigmaDT, gp, tstep);
    this->field->interpolation->evalN(Nt, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    evalB(B, this->testField, this->testField->interpolation, e, gp, gp->giveMaterialMode());
    D.copyColumn(d, 1);
    Bd.beTProductOf(B, d);
    answer.plusDyadUnsym(Bd, Nt, factor);
}

void BTdSigmadT::evaluate (FloatArray& answer, MPElement& cell, GaussPoint* gp, TimeStep* tstep) const  {
    // this is a partial linearization of BtSigma term with respect to temperature
    // thus the residual (rhs) contribution should come from BtSigma term
    answer.resize(this->testField->interpolation->giveNumberOfNodes(cell.giveGeometryType())*this->testField->size);
    answer.zero();
}

void BTdSigmadT::getDimensions(Element& cell) const  {}
void BTdSigmadT::initializeCell(Element& cell) const  {}


NTaTmTe:: NTaTmTe (const Variable *testField, const Variable* unknownField, BoundaryLoad* _bl, int bid, char btype) : Term(testField, unknownField), bl(_bl), boundaryID(bid), boundaryType(btype) {};
void NTaTmTe::evaluate_lin (FloatMatrix& answer, MPElement& e, GaussPoint* gp, TimeStep* tstep) const {
    FloatArray Nt;
    if (boundaryType == 's') {
        this->testField->interpolation->boundarySurfaceEvalN(Nt, boundaryID, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    } else {
        this->testField->interpolation->boundaryEdgeEvalN(Nt, boundaryID, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    }
    answer.resize(Nt.giveSize(), Nt.giveSize());
    answer.zero();
    answer.plusDyadUnsym(Nt, Nt, this->bl->giveProperty('a', tstep));
}

void NTaTmTe::evaluate_lin_add (FloatMatrix& answer, double factor, MPElement& e, GaussPoint* gp, TimeStep* tstep) const {
    // accumulates the upper triangle of factor a N N^T directly (the term is symmetric)
    FloatArray Nt;
    if (boundaryType == 's') {
        this->testField->interpolation->boundarySurfaceEvalN(Nt, boundaryID, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    } else {
        this->testField->interpolation->boundaryEdgeEvalN(Nt, boundaryID, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    }
    answer.plusDyadSymmUpper(Nt, factor * this->bl->giveProperty('a', tstep));
}

void NTaTmTe::evaluate (FloatArray& answer, MPElement& e, GaussPoint* gp, TimeStep* tstep) const  {
    FloatArray Nt, rt, Te, coords;
    if (boundaryType == 's') {
        this->testField->interpolation->boundarySurfaceEvalN(Nt, boundaryID, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    } else {
        this->testField->interpolation->boundaryEdgeEvalN(Nt, boundaryID, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
    }
    // get surface unknown vector
    
    e.getBoundaryUnknownVector(rt, this->field, VM_TotalIntrinsic, this->boundaryID, this->boundaryType, tstep);
    double t = Nt.dotProduct(rt);
    answer= Nt;
    if ( this->bl->giveFormulationType() == Load :: FT_Entity ) {
        coords = gp->giveNaturalCoordinates();
    } else {
        //this->computeSurfIpGlobalCoords(gcoords, gp->giveNaturalCoordinates(), iSurf);
        Coordinates gc;
        e.getGeometryInterpolation()->boundarySurfaceLocal2global(gc, this->boundaryID, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&e));
        coords = gc;
    }
    this->bl->computeValues(Te, tstep, coords, this->field->dofIDs, VM_TotalIntrinsic);
    answer *= this->bl->giveProperty('a', tstep)*(t-Te.at(1));
}

void NTaTmTe::getDimensions(Element& cell) const  {}
void NTaTmTe::initializeCell(Element& cell) const  {}

InternalTMFluxSourceTerm::InternalTMFluxSourceTerm (const Variable *testField, const Variable* unknownField, const Variable* temperatureField) : TMBTSigTerm(testField, unknownField, temperatureField) {}

void InternalTMFluxSourceTerm::evaluate (FloatArray& answer, MPElement& cell, GaussPoint* gp, TimeStep* tstep) const  {
    static thread_local FloatArray eps, n, f;
    static thread_local FloatMatrix B, N;
    this->computeTMgeneralizedStrain(eps, B, cell, gp, gp->giveMaterialMode(), tstep);
    cell.giveCrossSection()->giveMaterial(gp)->giveCharacteristicVector(f, MatResponseMode::IntSource, gp, tstep);
    this->testField->interpolation->evalN(n, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(&cell));    
    N.beNMatrixOf(n, testField->size);
    answer.beTProductOf(N, f);
}


} // end namespace oofem
