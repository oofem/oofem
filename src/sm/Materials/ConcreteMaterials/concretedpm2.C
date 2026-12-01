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

#include "concretedpm2.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "sm/Materials/structuralms.h"
#include "gausspoint.h"
#include "intarray.h"
#include "datastream.h"
#include "contextioerr.h"
#include "timestep.h"
#include "sm/Materials/structuralmaterial.h"
#include "sm/Materials/isolinearelasticmaterial.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "mathfem.h"
#include "classfactory.h"
#include "element.h"
#include <limits>

namespace oofem {
REGISTER_Material(ConcreteDPM2);

ConcreteDPM2Status::ConcreteDPM2Status(GaussPoint *gp) :
    StructuralMaterialStatus(gp)
{
    strainVector.resize(6);
    tempStrainVector.resize(6);
    stressVector.resize(6);
    tempStressVector.resize(6);
}

void
ConcreteDPM2Status::initTempStatus()
{
    // Call the function of the parent class to initialize the variables defined there.
    StructuralMaterialStatus::initTempStatus();

    this->tempDeletionFlag = this->deletionFlag;

    tempReducedStrain = reducedStrain;
    tempPlasticStrain = plasticStrain;

    tempKappaP = kappaP;
    tempAlpha = alpha;

    //Damage part
    tempEquivStrain = equivStrain;

    tempEquivStrainTension = equivStrainTension;
    tempEquivStrainCompression = equivStrainCompression;

    tempKappaDTension = kappaDTension;
    tempKappaDCompression = kappaDCompression;

    tempKappaDTensionOne = kappaDTensionOne;
    tempKappaDCompressionOne = kappaDCompressionOne;
    tempKappaDTensionTwo = kappaDTensionTwo;
    tempKappaDCompressionTwo = kappaDCompressionTwo;

    tempDamageTension = damageTension;
    tempDamageCompression = damageCompression;

    temp_state_flag = state_flag;
    tempRateFactor = rateFactor;
    tempRateFactorTension = rateFactorTension;
    tempRateFactorCompression = rateFactorCompression;
    tempRateStrain = rateStrain;
    tempRateStrainCompression = rateStrainCompression;

#ifdef keep_track_of_dissipated_energy
    tempStressWork = stressWork;
    tempDissWork = dissWork;
#endif
}

void
ConcreteDPM2Status::updateYourself(TimeStep *tStep)
{
    // Call corresponding function of the parent class to update
    // variables defined there.
    StructuralMaterialStatus::updateYourself(tStep);

    this->deletionFlag = this->tempDeletionFlag;

    // The step has converged, so the subdivision depth reached while solving
    // it is no longer binding: let the next step start from the full strain
    // increment again.
    this->subdivisionDepth = 0;
    this->startDepth = 0;

    // update variables defined in ConcreteDPM2Status

    alpha = tempAlpha;

    reducedStrain = tempReducedStrain;

    //Plasticity part
    plasticStrain = tempPlasticStrain;
    kappaP = tempKappaP;


    //Damage part
    equivStrain = tempEquivStrain;
    equivStrainTension = tempEquivStrainTension;
    equivStrainCompression = tempEquivStrainCompression;

    kappaDTension = tempKappaDTension;
    kappaDCompression = tempKappaDCompression;

    kappaDTensionOne = tempKappaDTensionOne;
    kappaDCompressionOne = tempKappaDCompressionOne;

    kappaDTensionTwo = tempKappaDTensionTwo;
    kappaDCompressionTwo = tempKappaDCompressionTwo;

    damageTension = tempDamageTension;
    damageCompression = tempDamageCompression;

    state_flag = temp_state_flag;

    rateFactor = tempRateFactor;
    rateFactorTension = tempRateFactorTension;
    rateFactorCompression = tempRateFactorCompression;

    rateStrain = tempRateStrain;
    rateStrainCompression = tempRateStrainCompression;

#ifdef keep_track_of_dissipated_energy
    stressWork = tempStressWork;
    dissWork = tempDissWork;
#endif
}

void
ConcreteDPM2Status::printOutputAt(FILE *file, TimeStep *tStep) const
{
    // Call corresponding function of the parent class to print
    StructuralMaterialStatus::printOutputAt(file, tStep);

    fprintf(file, "\tstatus { ");

    // print status flag
    switch ( state_flag ) {
    case ConcreteDPM2Status::ConcreteDPM2_Elastic:
        fprintf(file, "Elastic, ");
        break;
    case ConcreteDPM2Status::ConcreteDPM2_Unloading:
        fprintf(file, "Unloading, ");
        break;
    case ConcreteDPM2Status::ConcreteDPM2_Plastic:
        fprintf(file, "Plastic, ");
        break;
    case ConcreteDPM2Status::ConcreteDPM2_Damage:
        fprintf(file, "Damage, ");
        break;
    case ConcreteDPM2Status::ConcreteDPM2_PlasticDamage:
        fprintf(file, "PlasticDamage, ");
        break;
    }

    // print plastic strain vector and inelastic strain vector
    // expand the (possibly reduced-mode) strain to full form before the fixed-size arithmetic
    FloatArray fullStrain;
    StructuralMaterial::giveFullSymVectorForm(fullStrain, strainVector, gp->giveMaterialMode());
    auto inelasticStrainVector = ( ( FloatArrayF< 6 >(fullStrain) - plasticStrain ) * damageTension + plasticStrain ) * le;

    fprintf(file, " reduced ");
    for ( auto &val : reducedStrain ) {
        fprintf(file, " %.10e", val);
    }

    fprintf(file, " plastic ");
    for ( auto &val : plasticStrain ) {
        fprintf(file, " %.10e", val);
    }

    fprintf(file, " inelastic ");
    for ( auto &val : inelasticStrainVector ) {
        fprintf(file, " %.10e", val);
    }

    fprintf(file, " equivStrain %.10e,", equivStrain);

    fprintf(file, " kappaDTension %.10e,", kappaDTension);

    fprintf(file, " kappaDCompression %.10e,", kappaDCompression);

    fprintf(file, " kappaP %.10e,", kappaP);

    fprintf(file, " kappaDTensionOne %.10e,", kappaDTensionOne);

    fprintf(file, " kappaDCompressionOne %.10e,", kappaDCompressionOne);

    fprintf(file, " kappaDTensionTwo %.10e,", kappaDTensionTwo);

    fprintf(file, " kappaDCompressionTwo %.10e,", kappaDCompressionTwo);

    fprintf(file, " damageTension %.10e,", damageTension);

    fprintf(file, " damageCompression %.10e,", damageCompression);

    fprintf(file, " alpha %.10e,", this->alpha);

    fprintf(file, " rateFactor %.10e,", this->rateFactor);

#ifdef keep_track_of_dissipated_energy
    fprintf(file, " dissW %g, freeE %g, stressW %g ", this->dissWork, ( this->stressWork ) - ( this->dissWork ), this->stressWork);
#endif
    fprintf(file, "}\n");
}

void
ConcreteDPM2Status::saveContext(DataStream &stream, ContextMode mode)
{
    StructuralMaterialStatus::saveContext(stream, mode);

    contextIOResultType iores;


    if ( ( iores = plasticStrain.storeYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }
    if ( ( iores = reducedStrain.storeYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }


    if ( !stream.write(kappaP) ) {
        THROW_CIOERR(CIO_IOERR);
    }


    if ( !stream.write(le) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(alpha) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(equivStrain) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(equivStrainTension) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(equivStrainCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(kappaDTension) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(kappaDCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(kappaDTensionOne) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(kappaDCompressionOne) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(kappaDTensionTwo) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(kappaDCompressionTwo) ) {
        THROW_CIOERR(CIO_IOERR);
    }


    if ( !stream.write(damageTension) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(damageCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(deltaEquivStrain) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(rateFactor) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(rateStrain) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(rateFactorTension) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(rateFactorCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(rateStrainCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(state_flag) ) {
        THROW_CIOERR(CIO_IOERR);
    }


#ifdef keep_track_of_dissipated_energy
    if ( !stream.write(stressWork) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(dissWork) ) {
        THROW_CIOERR(CIO_IOERR);
    }

#endif
}


void
ConcreteDPM2Status::restoreContext(DataStream &stream, ContextMode mode)
{
    StructuralMaterialStatus::restoreContext(stream, mode);

    contextIOResultType iores;

    if ( ( iores = plasticStrain.restoreYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }
    if ( ( iores = reducedStrain.restoreYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }

    if ( !stream.read(kappaP) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(le) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(alpha) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(equivStrain) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(equivStrainTension) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(equivStrainCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(kappaDTension) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(kappaDCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(kappaDTensionOne) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(kappaDCompressionOne) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(kappaDTensionTwo) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(kappaDCompressionTwo) ) {
        THROW_CIOERR(CIO_IOERR);
    }


    if ( !stream.read(damageTension) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(damageCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(deltaEquivStrain) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(rateFactor) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(rateStrain) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(rateFactorTension) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(rateFactorCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(rateStrainCompression) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(state_flag) ) {
        THROW_CIOERR(CIO_IOERR);
    }


#ifdef keep_track_of_dissipated_energy
    if ( !stream.read(stressWork) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(dissWork) ) {
        THROW_CIOERR(CIO_IOERR);
    }

#endif
}

#ifdef keep_track_of_dissipated_energy
void
ConcreteDPM2Status::computeWork(GaussPoint *gp, double gf)
{
    auto tempTotalstrain = tempReducedStrain;
    auto totalstrain = reducedStrain;

    //Calculate increase or decrease of total strain tensor during iteration/step
    auto deltaTotalStrain = tempTotalstrain - totalstrain;

    // expand the (possibly reduced-mode) stress vectors to full form to match the full strains
    FloatArray tempStressFull, stressFull;
    StructuralMaterial::giveFullSymVectorForm(tempStressFull, tempStressVector, gp->giveMaterialMode());
    StructuralMaterial::giveFullSymVectorForm(stressFull, stressVector, gp->giveMaterialMode());

    //Calculate increase/decrease in total work
    double dSW = ( dot(tempStressFull, deltaTotalStrain) + dot(stressFull, deltaTotalStrain) ) / 2.;

    double tempStressWork = this->giveTempStressWork() + dSW;

    //Calculate temporary elastic strain
    auto tempElasticStrain = tempTotalstrain - tempPlasticStrain;

    //Calculate elastically stored energy density
    double We = dot(tempStressFull, tempElasticStrain) / 2.;

    // dissipative work density
    tempDissWork = tempStressWork - We;

    // to avoid extremely small negative dissipation due to round-off error
    // (note: gf is the dissipation density at complete failure, per unit volume)
    //Rough estimation of gf which is ok for this purpose

    if ( fabs(tempDissWork) < 1.e-12 * gf ) {
        tempDissWork = 0.;
    }

    this->setTempStressWork(tempStressWork);
    this->setTempDissWork(tempDissWork);
}
#endif

//   ********************************
//   *** CLASS CONCRETE DAMAGE PLASTICITY MODEL 2 ***
//   ********************************

#define IDM_ITERATION_LIMIT 1.e-8

ConcreteDPM2::ConcreteDPM2(int n, Domain *d) :
    StructuralMaterial(n, d),
    linearElasticMaterial(n, d)
{}


bool
ConcreteDPM2::hasMaterialModeCapability(MaterialMode mode) const
//
// returns whether receiver supports given mode
//
{
    return mode == _3dMat || mode == _1dMat || mode == _PlaneStress;
}


void
ConcreteDPM2::initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    // call the corresponding service for the linear elastic material
    StructuralMaterial::initializeFrom(ir);
    linearElasticMaterial.initializeFrom(ir);

    //damage flag
    this->damageFlag = 1; //Default value using damage in tension and compression according to IJSS CDPM2 paper.
    IR_GIVE_OPTIONAL_FIELD(ir, this->damageFlag, _IFT_ConcreteDPM2_damflag);

    // Replace the consistent tangent by (D + D^T)/2, so that it can be used
    // with a symmetric solver. Off by default: the algorithmic tangent of this
    // model is genuinely non-symmetric, and symmetrising it discards the
    // property that makes it worth computing. With the option off the material
    // reports the matrix as non-symmetric (isCharacteristicMtrxSymmetric), so
    // the full element matrix is built and unsymmetric storage is needed
    // (smtype 1); a symmetric scheme keeps only one triangle. checkConsistency
    // warns about this.
    int symFlag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, symFlag, _IFT_ConcreteDPM2_symtangent);
    this->symTangent = ( symFlag != 0 );

    // numerical tangent (central difference of the full plastic+damage response)
    int numTangentFlag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, numTangentFlag, _IFT_ConcreteDPM2_numtangent);
    this->numTangent = ( numTangentFlag != 0 );
    IR_GIVE_OPTIONAL_FIELD(ir, this->numTangentPert, _IFT_ConcreteDPM2_numtangentpert);

    // plane stress algorithm selector (0: dedicated return mapping, 1: legacy
    // generic 3d + out-of-plane-strain iteration), for comparative studies.
    this->oldPlaneStressFlag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->oldPlaneStressFlag, _IFT_ConcreteDPM2_oldps);

    // Newton formulation inside the dedicated plane-stress return mapping.
    // 0: reduced 3x3 branch + clipped dF/dKappa (default), 1: clip only,
    // 2: branch only (the previously released behaviour), 3: neither.
    this->psReturnFlag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->psReturnFlag, _IFT_ConcreteDPM2_psreturn);
    if ( this->psReturnFlag < 0 || this->psReturnFlag > 3 ) {
        OOFEM_ERROR("psreturn must be 0, 1, 2 or 3");
    }

    // Strain-subdivision control. 0: depth inherited across global iterations
    // and substep never grows within a call (default), 1: within-call only,
    // 2: neither (the previously released behaviour).
    this->psSubControlFlag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->psSubControlFlag, _IFT_ConcreteDPM2_pssubcontrol);
    if ( this->psSubControlFlag < 0 || this->psSubControlFlag > 2 ) {
        OOFEM_ERROR("pssubcontrol must be 0, 1 or 2");
    }

    // Consistency level of the plane-stress algorithmic tangent under strain
    // subdivision: subincrements up to this level are linearized one by one
    // (fully consistent), deeper ones are lumped into groups of size
    // 2^-pstangentlevel, each linearized as a single return. 10 (default)
    // keeps the tangent fully consistent; 0 always linearizes the whole
    // increment as one return.
    this->psTangentLevel = 10;
    IR_GIVE_OPTIONAL_FIELD(ir, this->psTangentLevel, _IFT_ConcreteDPM2_pstangentlevel);
    if ( this->psTangentLevel < 0 || this->psTangentLevel > 10 ) {
        OOFEM_ERROR("pstangentlevel must be between 0 and 10");
    }

    // Which matrix a plane-stress tangent request returns. 0 (default): fully
    // consistent including damage growth, 1: algorithmic elastoplastic tangent
    // alone, 2: nominal-stress tangent at frozen damage. Says nothing about
    // when the matrix is updated; that is stiffmode and manrmsteps.
    this->psStiffFlag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->psStiffFlag, _IFT_ConcreteDPM2_psstiff);
    if ( this->psStiffFlag < 0 || this->psStiffFlag > 2 ) {
        OOFEM_ERROR("psstiff must be 0, 1 or 2");
    }
    // psstiff 0 is complete for damflag 1 with a single return; where the
    // formula does not apply it falls back to the frozen-damage tangent, which
    // is decided where the matrix is asked for rather than here.

    // Optional give-up count for psstiff 0. Off by default: a step that does
    // not converge is normally cured by the step-length reduction of the
    // solver, not by changing the matrix.
    this->psStiffMaxIter = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->psStiffMaxIter, _IFT_ConcreteDPM2_psstiffmaxit);
    if ( this->psStiffMaxIter < 0 ) {
        OOFEM_ERROR("psstiffmaxit must not be negative");
    }

    // Per-step local-return statistics, off by default.
    this->psStatsFlag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->psStatsFlag, _IFT_ConcreteDPM2_psstats);
#ifdef _OPENMP
    if ( this->psStatsFlag ) {
        // The counters are shared by all integration points and are not
        // atomic, so the reported figures would be understated here. The
        // analysis itself is unaffected: nothing reads them back.
        OOFEM_WARNING("psstats: the plane-stress local-return statistics are not "
                      "synchronised and will be understated in a shared-memory "
                      "parallel build; computed results are unaffected");
    }
#endif

    // elastic parameters
    IR_GIVE_FIELD(ir, this->eM, _IFT_IsotropicLinearElasticMaterial_e)
    IR_GIVE_FIELD(ir, this->nu, _IFT_IsotropicLinearElasticMaterial_n);
    propertyDictionary.add('E', this->eM);
    propertyDictionary.add('n', this->nu);

    this->gM = this->eM / ( 2. * ( 1. + this->nu ) );
    this->kM = this->eM / ( 3. * ( 1. - 2. * this->nu ) );

    IR_GIVE_FIELD(ir, this->fc, _IFT_ConcreteDPM2_fc);
    IR_GIVE_FIELD(ir, this->ft, _IFT_ConcreteDPM2_ft);

    this->e0 = this->ft / this->eM;

    // default parameters
    this->ecc = 0.525;
    IR_GIVE_OPTIONAL_FIELD(ir, this->ecc, _IFT_ConcreteDPM2_ecc);
    this->yieldHardInitial = 0.3;
    IR_GIVE_OPTIONAL_FIELD(ir, this->yieldHardInitial, _IFT_ConcreteDPM2_kinit);

    //Inclination at transition point
    this->yieldHardPrimePeak = 0.01;
    IR_GIVE_OPTIONAL_FIELD(ir, this->yieldHardPrimePeak, _IFT_ConcreteDPM2_hp);

    if ( this->yieldHardPrimePeak < 0 ) {
        this->yieldHardPrimePeak = 0.;
        OOFEM_WARNING("kPrimePeak cannot be less than zero");
    } else if ( this->yieldHardPrimePeak > ( 1. - this->yieldHardInitial ) ) {
        this->yieldHardPrimePeak = 1. - this->yieldHardInitial;
        OOFEM_WARNING("kPrimePeak cannot be greater than 1.-kinit");
    }

    this->AHard = 8.e-2;
    IR_GIVE_OPTIONAL_FIELD(ir, this->AHard, _IFT_ConcreteDPM2_ahard);
    this->BHard = 3.e-3;
    IR_GIVE_OPTIONAL_FIELD(ir, this->BHard, _IFT_ConcreteDPM2_bhard);
    this->CHard = 2.;
    IR_GIVE_OPTIONAL_FIELD(ir, this->CHard, _IFT_ConcreteDPM2_chard);
    this->DHard = 1.e-6;
    IR_GIVE_OPTIONAL_FIELD(ir, this->DHard, _IFT_ConcreteDPM2_dhard);
    this->dilationConst = 0.85;
    IR_GIVE_OPTIONAL_FIELD(ir, this->dilationConst, _IFT_ConcreteDPM2_dilation);

    this->softeningType = 1; //0-Linear softening; 1-Bilinear softening; 2-Exponential
    IR_GIVE_OPTIONAL_FIELD(ir, this->softeningType, _IFT_ConcreteDPM2_softeningType);

    if ( softeningType > 2 ) {
        throw ValueInputException(ir, _IFT_ConcreteDPM2_softeningType, "softening type not implemented");
    }

    IR_GIVE_FIELD(ir, this->wf, _IFT_ConcreteDPM2_wf);

    if ( this->softeningType == 1 ) {
        this->ftOne = 0.3 * this->ft;
        IR_GIVE_OPTIONAL_FIELD(ir, this->ftOne, _IFT_ConcreteDPM2_ftOne);
        this->wfOne = 0.15 * this->wf;
        IR_GIVE_OPTIONAL_FIELD(ir, this->wfOne, _IFT_ConcreteDPM2_wfOne);
    }

    this->efCompression = 100.e-6;
    IR_GIVE_OPTIONAL_FIELD(ir, this->efCompression, _IFT_ConcreteDPM2_efc);

    this->ASoft = 15;
    IR_GIVE_OPTIONAL_FIELD(ir, this->ASoft, _IFT_ConcreteDPM2_asoft);

    this->BSoft = 1.;
    IR_GIVE_OPTIONAL_FIELD(ir, this->BSoft, _IFT_ConcreteDPM2_bsoft);

    this->helem = 0.;
    IR_GIVE_OPTIONAL_FIELD(ir, this->helem, _IFT_ConcreteDPM2_helem);


    //Compute m
    m = 3. * ( pow(this->fc, 2.) - pow(this->ft, 2.) ) / ( this->fc * this->ft ) * this->ecc / ( this->ecc + 1. );

    //Compute default value of dilationConst
    this->yieldTol = 1.e-6;
    IR_GIVE_OPTIONAL_FIELD(ir, this->yieldTol, _IFT_ConcreteDPM2_yieldtol);

    this->yieldTolDamage = this->yieldTol * 10.;

    this->newtonIter = 100;
    IR_GIVE_OPTIONAL_FIELD(ir, this->newtonIter, _IFT_ConcreteDPM2_newtoniter);

    this->strengthRateType = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->strengthRateType, _IFT_ConcreteDPM2_strengthratetype);
    if ( this->strengthRateType < 0 || this->strengthRateType > 2 ) {
        OOFEM_ERROR("strength rate type not implemented. Must be 0, 1 or 2\n");
    }

    this->deltaTime = -1.;
    this->energyRateExponent = 0.;
    if ( this->strengthRateType > 0 ) {
        IR_GIVE_OPTIONAL_FIELD(ir, this->deltaTime, _IFT_ConcreteDPM2_deltatime);
        // eratetype 0 and 1 are equivalent to the exponents 0 and 1
        int energyRateType = 0;
        IR_GIVE_OPTIONAL_FIELD(ir, energyRateType, _IFT_ConcreteDPM2_energyratetype);
        if ( energyRateType < 0 || energyRateType > 1 ) {
            throw ValueInputException(ir, _IFT_ConcreteDPM2_energyratetype, "must be 0 or 1. Use erateexp for other exponents");
        }
        this->energyRateExponent = energyRateType;
        IR_GIVE_OPTIONAL_FIELD(ir, this->energyRateExponent, _IFT_ConcreteDPM2_energyrateexponent);
        if ( this->energyRateExponent < 0. || this->energyRateExponent > 1. ) {
            throw ValueInputException(ir, _IFT_ConcreteDPM2_energyrateexponent, "must be between 0 and 1");
        }
    }
}


bool
ConcreteDPM2::isCharacteristicMtrxSymmetric(MatResponseMode rMode) const
{
    if ( rMode == ElasticStiffness ) {
        return true;
    }

    // The algorithmic tangent, and the plane-stress secant of the default
    // damage formulation, are not symmetric; symtangent replaces them by
    // (D + D^T)/2. The plane-stress numerical tangent is deliberately left
    // unsymmetrised so that it stays an independent reference, so a numerical
    // tangent never promises symmetry, even where it happens to hold.
    return this->symTangent && !this->numTangent;
}


int
ConcreteDPM2::checkConsistency()
{
    if ( !this->symTangent ) {
        // The engineering model owns the sparse matrix type and does not expose
        // it, so the combination cannot be verified here; this is an advisory.
        // It is deliberately not OOFEM_WARNING: symtangent 0 is the default and
        // a legitimate setting, and the regression tests run with -Werror.
        OOFEM_LOG_WARNING("ConcreteDPM2 %d: symtangent is 0, so the stiffness is not symmetric. "
                          "It needs an unsymmetric sparse matrix (smtype 1); a symmetric "
                          "storage scheme keeps one triangle and discards the rest. "
                          "Use symtangent 1 to symmetrise the stiffness instead.\n",
                          this->giveNumber() );
    }

    return StructuralMaterial::checkConsistency();
}


void
ConcreteDPM2::saveContext(DataStream &stream, ContextMode mode)
{
    StructuralMaterial::saveContext(stream, mode);
    if ( ( mode & CM_Definition ) ) {
        if ( !stream.write(fc) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(ft) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(ecc) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(damageFlag) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(oldPlaneStressFlag) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(psReturnFlag) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(psSubControlFlag) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(e0) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(AHard) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(BHard) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(CHard) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(DHard) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(hardeningModulus) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(ASoft) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(yieldHardPrimePeak) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(yieldHardInitial) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(dilationConst) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(m) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(mQ) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(helem) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(eM) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(gM) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(kM) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(nu) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(efCompression) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(wf) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(wfOne) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(ftOne) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(yieldTol) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(yieldTolDamage) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(newtonIter) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(softeningType) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(deltaTime) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(strengthRateType) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.write(energyRateExponent) ) {
            THROW_CIOERR(CIO_IOERR);
        }
    }


    linearElasticMaterial.saveContext(stream, mode);
}

void
ConcreteDPM2::restoreContext(DataStream &stream, ContextMode mode)
{
    StructuralMaterial::restoreContext(stream, mode);
    if ( ( mode & CM_Definition ) ) {
        if ( !stream.read(fc) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(ft) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(ecc) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(damageFlag) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(oldPlaneStressFlag) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(psReturnFlag) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(psSubControlFlag) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(e0) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(AHard) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(BHard) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(CHard) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(DHard) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(hardeningModulus) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(ASoft) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(yieldHardPrimePeak) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(yieldHardInitial) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(dilationConst) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(m) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(mQ) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(helem) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(eM) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(gM) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(kM) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(nu) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(efCompression) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(wf) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(wfOne) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(ftOne) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(yieldTol) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(yieldTolDamage) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(newtonIter) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(softeningType) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(deltaTime) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(strengthRateType) ) {
            THROW_CIOERR(CIO_IOERR);
        }
        if ( !stream.read(energyRateExponent) ) {
            THROW_CIOERR(CIO_IOERR);
        }
    }
    linearElasticMaterial.restoreContext(stream, mode);
}




FloatArrayF< 6 >
ConcreteDPM2::giveRealStressVector_3d(const FloatArrayF< 6 > &fullStrainVector, GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    // Initialize temp variables for this gauss point
    status->initTempStatus();

    // Skip an element that was already marked for deletion in a previous step.
    if ( status->giveTempDeletionFlag() == 1 ) {
        FloatArrayF< 6 >stress;
        status->letTempStressVectorBe(stress);
        return stress;
    }

    //    Remove thermal/shrinkage strains
    auto thermalStrain = this->computeStressIndependentStrainVector_3d(gp, tStep, VM_Total);

    auto strainVector = fullStrainVector - thermalStrain;

    status->letTempReducedStrainBe(strainVector);

    //Calculate time increment
    double dt = deltaTime;
    if ( dt == -1 ) {
        if ( tStep->giveTimeIncrement() == 0 ) { //Problem with the first step. For some reason the time increment is zero
            dt = 1.;
        } else {
            dt = tStep->giveTimeIncrement();
        }
    }

    auto D = this->linearElasticMaterial.give3dMaterialStiffnessMatrix(ElasticStiffness, gp, tStep);
    // perform plasticity return
    auto effectiveStress = performPlasticityReturn(gp, D, strainVector);

    FloatArrayF< 6 >effectiveStressTension;
    FloatArrayF< 6 >effectiveStressCompression;
    FloatArrayF< 6 >stress;

    double alpha = 0.;

    if ( this->damageFlag != 0 ) {//Apply damage
        alpha  = computeAlpha(effectiveStressTension, effectiveStressCompression, effectiveStress);
        auto damages = computeDamage(strainVector, D, dt, gp, tStep, alpha, effectiveStress);

        if ( this->damageFlag == 1 ) { //Default as described in IJSS CDPM2 article
            stress = effectiveStressTension * ( 1. - damages.at(1) ) + effectiveStressCompression * ( 1. - damages.at(2) );
        } else if ( this->damageFlag == 2 ) {  //Simplified version without split of stress but two damage variables
            stress = effectiveStress * ( 1. - ( 1. - alpha ) * damages.at(1) ) * ( 1. - alpha * damages.at(2) );
        } else if ( this->damageFlag == 3 ) { //Consider only tensile damage. Reduction to a fully isotropic model. Similar to CDPM article.
            stress = effectiveStress * ( 1. - damages.at(1) );
        } else {
            OOFEM_ERROR("Unknown value of damage flag. Must be 0, 1, 2 or 3");
        }
    } else {
        stress = effectiveStress;
    }

    status->letTempStrainVectorBe(fullStrainVector);
    status->letTempAlphaBe(alpha);
    // Rate factor for the next step
    updateRateFactor(alpha, dt, gp);
    status->letTempStressVectorBe(stress);
    status->letTempEffectiveStressBe(effectiveStress);
#ifdef keep_track_of_dissipated_energy
    double gf = pow(ft, 2) / this->eM; //rough estimation only for this purpose
    status->computeWork(gp, gf);
#endif
    assignStateFlag(gp);
    return stress;
}


FloatArrayF< 1 >
ConcreteDPM2::giveRealStressVector_1d(const FloatArrayF< 1 > &fullStrainVector, GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    // Initialize temp variables for this gauss point
    status->initTempStatus();

    // Skip an element that was already marked for deletion in a previous step.
    if ( status->giveTempDeletionFlag() == 1 ) {
        return FloatArrayF< 1 >();
    }

    // Remove thermal/shrinkage strains
    auto thermalStrain = this->computeStressIndependentStrainVector(gp, tStep, VM_Total);
    double strain = fullStrainVector.at(1);
    if ( thermalStrain.giveSize() > 0 ) {
        strain -= thermalStrain.at(1);
    }

    // Store the mechanical strain (padded into the 6-component status field)
    FloatArrayF< 6 >reducedStrain;
    reducedStrain.at(1) = strain;
    status->letTempReducedStrainBe(reducedStrain);

    // Calculate time increment
    double dt = deltaTime;
    if ( dt == -1 ) {
        if ( tStep->giveTimeIncrement() == 0 ) {
            dt = 1.;
        } else {
            dt = tStep->giveTimeIncrement();
        }
    }

    // perform plasticity return
    double effectiveStress = performPlasticityReturn1d(gp, strain);

    double alpha = ( effectiveStress >= 0. ) ? 0. : 1.;

    double stress;
    if ( this->damageFlag != 0 ) { //Apply damage
        auto damages = computeDamage1d(strain, gp, alpha, effectiveStress);

        double effectiveStressTension = ( effectiveStress >= 0. ) ? effectiveStress : 0.;
        double effectiveStressCompression = ( effectiveStress < 0. ) ? effectiveStress : 0.;

        if ( this->damageFlag == 1 ) { //Default as described in IJSS CDPM2 article
            stress = effectiveStressTension * ( 1. - damages.at(1) ) + effectiveStressCompression * ( 1. - damages.at(2) );
        } else if ( this->damageFlag == 2 ) {  //Simplified version without split of stress but two damage variables
            stress = effectiveStress * ( 1. - ( 1. - alpha ) * damages.at(1) ) * ( 1. - alpha * damages.at(2) );
        } else if ( this->damageFlag == 3 ) { //Consider only tensile damage. Reduction to a fully isotropic model.
            stress = effectiveStress * ( 1. - damages.at(1) );
        } else {
            OOFEM_ERROR("Unknown value of damage flag. Must be 0, 1, 2 or 3");
        }
    } else {
        stress = effectiveStress;
    }

    FloatArrayF< 6 >effectiveStress6;
    effectiveStress6.at(1) = effectiveStress;

    status->letTempStrainVectorBe(FloatArrayF< 1 >{ fullStrainVector.at(1) });
    status->letTempAlphaBe(alpha);
    // Rate factor for the next step
    updateRateFactor(alpha, dt, gp);
    status->letTempStressVectorBe(FloatArrayF< 1 >{ stress });
    status->letTempEffectiveStressBe(effectiveStress6);
#ifdef keep_track_of_dissipated_energy
    double gf = pow(ft, 2) / this->eM; //rough estimation only for this purpose
    status->computeWork(gp, gf);
#endif
    assignStateFlag(gp);
    return FloatArrayF< 1 >{ stress };
}


FloatArrayF< 2 >
ConcreteDPM2::computeDamage(const FloatArrayF< 6 > &strain,
                            const FloatMatrixF< 6, 6 > &D,
                            double deltaTime,
                            GaussPoint *gp,
                            TimeStep *tStep,
                            double tempAlpha,
                            const FloatArrayF< 6 > &effectiveStress) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    double tempEquivStrain;
    double deltaPlasticStrainNorm;
    double tempDamageTension = 0.0;
    double tempDamageCompression = 0.0;

    double tempKappaDTension = 0.0, tempKappaDCompression = 0.0;
    double tempKappaDTensionOne = 0.0, tempKappaDTensionTwo = 0.0;
    double tempKappaDCompressionOne = 0.0, tempKappaDCompressionTwo = 0.0;

    double minEquivStrain = 0.;

    double sig, rho, theta;
    //Calculate coordinates
    computeCoordinates(effectiveStress, sig, rho, theta);

    int unAndReloadingFlag = checkForUnAndReloading(tempEquivStrain, minEquivStrain, D, gp);

    //Equivalent strains are stored without the rate factor and divided by it here,
    //so that damage starts when the effective stress reaches the scaled yield surface.
    double rateFactor = giveCurrentRateFactor(gp);


    //Compute equivalent strains for  tension and compression
    double tempEquivStrainTension = 0.;
    double tempEquivStrainCompression = 0.;

    tempEquivStrainTension = ( status->giveEquivStrainTension() + ( tempEquivStrain - status->giveEquivStrain() ) ) / rateFactor;

    if ( unAndReloadingFlag == 0 ) { //Standard way
        tempEquivStrainCompression = ( status->giveEquivStrainCompression() + ( tempAlpha * ( tempEquivStrain - status->giveEquivStrain() ) ) ) / rateFactor;
    } else {
        tempEquivStrainCompression = ( status->giveEquivStrainCompression() + status->giveAlpha() * ( minEquivStrain - status->giveEquivStrain() ) + ( tempAlpha * ( tempEquivStrain - minEquivStrain ) ) ) / rateFactor;
    }

    double fTension = tempEquivStrainTension - status->giveKappaDTension();
    double fCompression = tempEquivStrainCompression - status->giveKappaDCompression();

    //Normalize the fs
    fTension = fTension / e0;
    fCompression = fCompression / e0;

    double ductilityMeasure = computeDuctilityMeasureDamage(gp, sig, rho);
    double deltaPlasticStrainNormTension, deltaPlasticStrainNormCompression;

    if ( fTension < -yieldTolDamage && fCompression < -yieldTolDamage ) {
        //Neither tension nor compression is active

        tempKappaDTension = status->giveKappaDTension();
        tempKappaDTensionOne = status->giveKappaDTensionOne();
        tempKappaDTensionTwo = status->giveKappaDTensionTwo();

        tempKappaDCompression = status->giveKappaDCompression();
        tempKappaDCompressionOne = status->giveKappaDCompressionOne();
        tempKappaDCompressionTwo = status->giveKappaDCompressionTwo();

        tempDamageTension = status->giveDamageTension();
        tempDamageCompression = status->giveDamageCompression();
    } else if ( fTension >= -yieldTolDamage && fCompression < -yieldTolDamage ) {   //Only tension is active
        //Update tension history variables
        tempKappaDTension = tempEquivStrainTension;
        deltaPlasticStrainNorm = computeDeltaPlasticStrainNormTension(tempKappaDTension, status->giveKappaDTension(), gp);
        tempKappaDTensionOne = status->giveKappaDTensionOne() + deltaPlasticStrainNorm / ductilityMeasure / rateFactor;
        tempKappaDTensionTwo = status->giveKappaDTensionTwo() + ( tempKappaDTension - status->giveKappaDTension() ) / ductilityMeasure;

        //Nothing changes for compression history variables
        tempKappaDCompression = status->giveKappaDCompression();
        tempKappaDCompressionOne = status->giveKappaDCompressionOne();
        tempKappaDCompressionTwo = status->giveKappaDCompressionTwo();

        //Initialise damage with tensile history variable
        this->initDamaged(tempKappaDTension, strain, gp);

        tempDamageTension = computeDamageParamTension(tempKappaDTension, tempKappaDTensionOne, tempKappaDTensionTwo, status->giveLe(), status->giveDamageTension(), rateFactor, gp);

        tempDamageCompression = status->giveDamageCompression();
    } else if ( fTension < -yieldTolDamage && fCompression >= -yieldTolDamage ) {
        //Only compression is active

        //Nothing changes for the history variables in tension
        tempKappaDTension = status->giveKappaDTension();
        tempKappaDTensionOne = status->giveKappaDTensionOne();
        tempKappaDTensionTwo = status->giveKappaDTensionTwo();

        //Update compression history variables
        tempKappaDCompression = tempEquivStrainCompression;
        deltaPlasticStrainNormCompression = computeDeltaPlasticStrainNormCompression(tempAlpha, tempKappaDCompression, status->giveKappaDCompression(), gp, rho / rateFactor);
        tempKappaDCompressionOne = status->giveKappaDCompressionOne() + deltaPlasticStrainNormCompression / ( ductilityMeasure * rateFactor );
        tempKappaDCompressionTwo = status->giveKappaDCompressionTwo() + ( tempKappaDCompression - status->giveKappaDCompression() ) / ductilityMeasure;

        //Determine damage parameters
        tempDamageTension = status->giveDamageTension();
        tempDamageCompression = computeDamageParamCompression(tempKappaDCompression, tempKappaDCompressionOne, tempKappaDCompressionTwo, status->giveDamageCompression(), rateFactor);
    } else if ( fTension >= -yieldTolDamage && fCompression >= -yieldTolDamage ) {
        //Both tension and compression is active

        //Update tension history variables
        tempKappaDTension = tempEquivStrainTension;
        deltaPlasticStrainNormTension = computeDeltaPlasticStrainNormTension(tempKappaDTension, status->giveKappaDTension(), gp);
        tempKappaDTensionOne = status->giveKappaDTensionOne() + deltaPlasticStrainNormTension / ( ductilityMeasure * rateFactor );
        tempKappaDTensionTwo = status->giveKappaDTensionTwo() + ( tempKappaDTension - status->giveKappaDTension() ) / ductilityMeasure;

        //Update the compression history variables
        tempKappaDCompression = tempEquivStrainCompression;
        deltaPlasticStrainNormCompression =
            computeDeltaPlasticStrainNormCompression(tempAlpha, tempKappaDCompression, status->giveKappaDCompression(), gp, rho / rateFactor);
        tempKappaDCompressionOne = status->giveKappaDCompressionOne() + deltaPlasticStrainNormCompression / ( ductilityMeasure * rateFactor );
        tempKappaDCompressionTwo = status->giveKappaDCompressionTwo() +
                                   ( tempKappaDCompression - status->giveKappaDCompression() ) / ductilityMeasure;

        //Determine the damage parameters
        this->initDamaged(tempKappaDTension, strain, gp);

        tempDamageTension = computeDamageParamTension(tempKappaDTension, tempKappaDTensionOne, tempKappaDTensionTwo, status->giveLe(), status->giveDamageTension(), rateFactor, gp);

        tempDamageCompression = computeDamageParamCompression(tempKappaDCompression, tempKappaDCompressionOne, tempKappaDCompressionTwo, status->giveDamageCompression(), rateFactor);
    }

    //Write all temp history variables to the status
    status->letTempEquivStrainBe(tempEquivStrain);

    //Tension
    status->letTempEquivStrainTensionBe(tempEquivStrainTension * rateFactor);
    status->letTempKappaDTensionBe(tempKappaDTension);
    status->letTempKappaDTensionOneBe(tempKappaDTensionOne);
    status->letTempKappaDTensionTwoBe(tempKappaDTensionTwo);
    status->letTempDamageTensionBe(tempDamageTension);

    //Compression
    status->letTempEquivStrainCompressionBe(tempEquivStrainCompression * rateFactor);
    status->letTempKappaDCompressionBe(tempKappaDCompression);
    status->letTempKappaDCompressionOneBe(tempKappaDCompressionOne);
    status->letTempKappaDCompressionTwoBe(tempKappaDCompressionTwo);
    status->letTempDamageCompressionBe(tempDamageCompression);

    return {
        tempDamageTension, tempDamageCompression
    };
}


FloatArrayF< 2 >
ConcreteDPM2::computeDamage1d(double strain, GaussPoint *gp, double tempAlpha, double effectiveStress) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    double tempEquivStrain;
    double deltaPlasticStrainNorm;
    double tempDamageTension = 0.0;
    double tempDamageCompression = 0.0;

    double tempKappaDTension = 0.0, tempKappaDCompression = 0.0;
    double tempKappaDTensionOne = 0.0, tempKappaDTensionTwo = 0.0;
    double tempKappaDCompressionOne = 0.0, tempKappaDCompressionTwo = 0.0;

    double minEquivStrain = 0.;

    double sig, rho, theta;
    computeTrialCoordinates1d(effectiveStress, sig, rho, theta);

    int unAndReloadingFlag = checkForUnAndReloading1d(tempEquivStrain, minEquivStrain, gp);

    //Equivalent strains are stored without the rate factor and divided by it here,
    //so that damage starts when the effective stress reaches the scaled yield surface.
    double rateFactor = giveCurrentRateFactor(gp);

    double tempEquivStrainTension = ( status->giveEquivStrainTension() + ( tempEquivStrain - status->giveEquivStrain() ) ) / rateFactor;
    double tempEquivStrainCompression;
    if ( unAndReloadingFlag == 0 ) {
        tempEquivStrainCompression = ( status->giveEquivStrainCompression() + ( tempAlpha * ( tempEquivStrain - status->giveEquivStrain() ) ) ) / rateFactor;
    } else {
        tempEquivStrainCompression = ( status->giveEquivStrainCompression() + status->giveAlpha() * ( minEquivStrain - status->giveEquivStrain() ) + ( tempAlpha * ( tempEquivStrain - minEquivStrain ) ) ) / rateFactor;
    }

    double fTension = ( tempEquivStrainTension - status->giveKappaDTension() ) / e0;
    double fCompression = ( tempEquivStrainCompression - status->giveKappaDCompression() ) / e0;

    double ductilityMeasure = computeDuctilityMeasureDamage(gp, sig, rho);
    double deltaPlasticStrainNormTension, deltaPlasticStrainNormCompression;

    if ( fTension < -yieldTolDamage && fCompression < -yieldTolDamage ) {
        tempKappaDTension = status->giveKappaDTension();
        tempKappaDTensionOne = status->giveKappaDTensionOne();
        tempKappaDTensionTwo = status->giveKappaDTensionTwo();

        tempKappaDCompression = status->giveKappaDCompression();
        tempKappaDCompressionOne = status->giveKappaDCompressionOne();
        tempKappaDCompressionTwo = status->giveKappaDCompressionTwo();

        tempDamageTension = status->giveDamageTension();
        tempDamageCompression = status->giveDamageCompression();
    } else if ( fTension >= -yieldTolDamage && fCompression < -yieldTolDamage ) {
        tempKappaDTension = tempEquivStrainTension;
        deltaPlasticStrainNorm = computeDeltaPlasticStrainNormTension(tempKappaDTension, status->giveKappaDTension(), gp);
        tempKappaDTensionOne = status->giveKappaDTensionOne() + deltaPlasticStrainNorm / ductilityMeasure / rateFactor;
        tempKappaDTensionTwo = status->giveKappaDTensionTwo() + ( tempKappaDTension - status->giveKappaDTension() ) / ductilityMeasure;

        tempKappaDCompression = status->giveKappaDCompression();
        tempKappaDCompressionOne = status->giveKappaDCompressionOne();
        tempKappaDCompressionTwo = status->giveKappaDCompressionTwo();

        this->initDamaged1d(tempKappaDTension, gp);

        tempDamageTension = computeDamageParamTension(tempKappaDTension, tempKappaDTensionOne, tempKappaDTensionTwo, status->giveLe(), status->giveDamageTension(), rateFactor, gp);

        tempDamageCompression = status->giveDamageCompression();
    } else if ( fTension < -yieldTolDamage && fCompression >= -yieldTolDamage ) {
        tempKappaDTension = status->giveKappaDTension();
        tempKappaDTensionOne = status->giveKappaDTensionOne();
        tempKappaDTensionTwo = status->giveKappaDTensionTwo();

        tempKappaDCompression = tempEquivStrainCompression;
        deltaPlasticStrainNormCompression = computeDeltaPlasticStrainNormCompression(tempAlpha, tempKappaDCompression, status->giveKappaDCompression(), gp, rho / rateFactor);
        tempKappaDCompressionOne = status->giveKappaDCompressionOne() + deltaPlasticStrainNormCompression / ( ductilityMeasure * rateFactor );
        tempKappaDCompressionTwo = status->giveKappaDCompressionTwo() + ( tempKappaDCompression - status->giveKappaDCompression() ) / ductilityMeasure;

        tempDamageTension = status->giveDamageTension();
        tempDamageCompression = computeDamageParamCompression(tempKappaDCompression, tempKappaDCompressionOne, tempKappaDCompressionTwo, status->giveDamageCompression(), rateFactor);
    } else if ( fTension >= -yieldTolDamage && fCompression >= -yieldTolDamage ) {
        tempKappaDTension = tempEquivStrainTension;
        deltaPlasticStrainNormTension = computeDeltaPlasticStrainNormTension(tempKappaDTension, status->giveKappaDTension(), gp);
        tempKappaDTensionOne = status->giveKappaDTensionOne() + deltaPlasticStrainNormTension / ( ductilityMeasure * rateFactor );
        tempKappaDTensionTwo = status->giveKappaDTensionTwo() + ( tempKappaDTension - status->giveKappaDTension() ) / ductilityMeasure;

        tempKappaDCompression = tempEquivStrainCompression;
        deltaPlasticStrainNormCompression = computeDeltaPlasticStrainNormCompression(tempAlpha, tempKappaDCompression, status->giveKappaDCompression(), gp, rho / rateFactor);
        tempKappaDCompressionOne = status->giveKappaDCompressionOne() + deltaPlasticStrainNormCompression / ( ductilityMeasure * rateFactor );
        tempKappaDCompressionTwo = status->giveKappaDCompressionTwo() + ( tempKappaDCompression - status->giveKappaDCompression() ) / ductilityMeasure;

        this->initDamaged1d(tempKappaDTension, gp);

        tempDamageTension = computeDamageParamTension(tempKappaDTension, tempKappaDTensionOne, tempKappaDTensionTwo, status->giveLe(), status->giveDamageTension(), rateFactor, gp);

        tempDamageCompression = computeDamageParamCompression(tempKappaDCompression, tempKappaDCompressionOne, tempKappaDCompressionTwo, status->giveDamageCompression(), rateFactor);
    }

    status->letTempEquivStrainBe(tempEquivStrain);

    status->letTempEquivStrainTensionBe(tempEquivStrainTension * rateFactor);
    status->letTempKappaDTensionBe(tempKappaDTension);
    status->letTempKappaDTensionOneBe(tempKappaDTensionOne);
    status->letTempKappaDTensionTwoBe(tempKappaDTensionTwo);
    status->letTempDamageTensionBe(tempDamageTension);

    status->letTempEquivStrainCompressionBe(tempEquivStrainCompression * rateFactor);
    status->letTempKappaDCompressionBe(tempKappaDCompression);
    status->letTempKappaDCompressionOneBe(tempKappaDCompressionOne);
    status->letTempKappaDCompressionTwoBe(tempKappaDCompressionTwo);
    status->letTempDamageCompressionBe(tempDamageCompression);

    return {
        tempDamageTension, tempDamageCompression
    };
}


int
ConcreteDPM2::checkForUnAndReloading1d(double &tempEquivStrain, double &minEquivStrain, GaussPoint *gp) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    double oldStrain = status->giveReducedStrain().at(1);
    double strain = status->giveTempReducedStrain().at(1);

    // temp effective stress from the 1D elastic relation
    double tempEffectiveStress = this->eM * ( strain - status->giveTempPlasticStrain().at(1) );

    double sig, rho, theta;
    computeTrialCoordinates1d(tempEffectiveStress, sig, rho, theta);
    tempEquivStrain = computeEquivalentStrain(sig, rho, theta);

    double equivStrain = status->giveEquivStrain();

    double effectiveStress = this->eM * ( oldStrain - status->givePlasticStrain().at(1) );
    double deltaEffectiveStress = tempEffectiveStress - effectiveStress;

    computeTrialCoordinates1d(effectiveStress + 0.01 * deltaEffectiveStress, sig, rho, theta);
    double equivStrainPlus = computeEquivalentStrain(sig, rho, theta);

    computeTrialCoordinates1d(effectiveStress + 0.99 * deltaEffectiveStress, sig, rho, theta);
    double tempEquivStrainMinus = computeEquivalentStrain(sig, rho, theta);

    int unloadingFlag = 0;
    minEquivStrain = equivStrain;

    if ( ( equivStrain > equivStrainPlus && tempEquivStrain > tempEquivStrainMinus ) &&
         ( fabs(equivStrainPlus - equivStrain) > yieldTolDamage / 100. && fabs(tempEquivStrainMinus - tempEquivStrain) > yieldTolDamage / 100. ) ) {
        unloadingFlag = 1;
        for ( double k = 1.0; k <= 100.0; k = k + 1.0 ) {
            computeTrialCoordinates1d(effectiveStress + k / 100. * deltaEffectiveStress, sig, rho, theta);
            double midEquivStrain = computeEquivalentStrain(sig, rho, theta);
            if ( midEquivStrain <= minEquivStrain ) {
                minEquivStrain = midEquivStrain;
            } else {
                return unloadingFlag;
            }
        }
    }
    return unloadingFlag;
}


void
ConcreteDPM2::initDamaged1d(double kappaD, GaussPoint *gp) const
{
    if ( kappaD <= e0 * ( 1. - yieldTolDamage ) ) {
        return;
    }

    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    if ( helem > 0. ) {
        status->setLe(helem);
    } else if ( ( status->giveDamageTension() == 0. && status->giveDamageCompression() == 0. ) || status->giveLe() == 0. ) {
        // characteristic length of a 1D element is its length
        status->setLe( gp->giveElement()->computeLength() );
    }
}


FloatMatrixF< 1, 1 >
ConcreteDPM2::give1dStressStiffMtrx(MatResponseMode mode, GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    if ( mode == TangentStiffness ) {
        const int stateFlag = status->giveTempStateFlag();
        if ( stateFlag == ConcreteDPM2Status::ConcreteDPM2_PlasticDamage || stateFlag == ConcreteDPM2Status::ConcreteDPM2_Plastic ) {
            if ( this->numTangent ) {
                return this->compute1dNumericalTangent(gp, tStep);
            }
            // The return ended elastically if the plastic multiplier is zero: use the secant below.
            if ( status->giveDeltaLambda() > 0. ) {
                return this->compute1dTangentStiffness(gp, tStep);
            }
        }
    }

    if ( mode == SecantStiffness || mode == TangentStiffness ) {
        double om = ( status->giveTempEffectiveStress().at(1) >= 0. || this->damageFlag == 3 ) ? status->giveTempDamageTension() : status->giveTempDamageCompression();
        if ( om > 0.999999 ) {
            om = 0.999999;
        }
        return FloatMatrixF< 1, 1 >{ this->eM * ( 1. - om ) };
    }

    // Elastic
    return FloatMatrixF< 1, 1 >{ this->eM };
}


FloatMatrixF< 1, 1 >
ConcreteDPM2::compute1dTangentStiffness(GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );

    // Scaled stress, see compute3dTangentStiffness
    double sigma = status->giveTempEffectiveStress().at(1) / giveCurrentRateFactor(gp);
    double tempKappa = status->giveTempKappaP();
    double deltaLambda = status->giveDeltaLambda();

    // Consistent 1D tangent: [J^-1]_sigma,sigma * E, J the 3x3 return Jacobian
    auto jacobian = compute1dJacobian(sigma, tempKappa, deltaLambda);
    auto invJacobian = inv(jacobian);
    double answer = invJacobian.at(1, 1) * this->eM;

    // Damage scaling. In 1D, the split (damflag 1) reduces to one damage variable selected by the stress sign.
    double omegaTension = min(status->giveTempDamageTension(), 0.999999);
    double omegaCompression = min(status->giveTempDamageCompression(), 0.999999);
    double alpha = status->giveTempAlpha();
    if ( damageFlag == 1 ) {
        answer *= 1. - ( sigma >= 0. ? omegaTension : omegaCompression );
    } else if ( damageFlag == 2 ) {
        answer *= ( 1. - ( 1. - alpha ) * omegaTension ) * ( 1. - alpha * omegaCompression );
    } else if ( damageFlag == 3 ) {
        answer *= ( 1. - omegaTension );
    }

    return FloatMatrixF< 1, 1 >{ answer };
}

int
ConcreteDPM2::checkForUnAndReloading(double &tempEquivStrain,
                                     double &minEquivStrain,
                                     const FloatMatrixF< 6, 6 > &D,
                                     GaussPoint *gp) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    //Access old and new strains
    const auto &oldStrain = status->giveReducedStrain();
    const auto &strain = status->giveTempReducedStrain();

    //Compute the temp equivalent strain
    auto tempElasticStrain = strain - status->giveTempPlasticStrain();
    auto tempEffectiveStress = dot(D, tempElasticStrain);

    double sigEffective, rhoEffective, thetaEffective;
    computeCoordinates(tempEffectiveStress, sigEffective, rhoEffective, thetaEffective);
    tempEquivStrain = computeEquivalentStrain(sigEffective, rhoEffective, thetaEffective);
    //Get the equivalent strain from the status
    double equivStrain = status->giveEquivStrain();

    //Compute the increment of effective stress
    auto elasticStrain = oldStrain - status->givePlasticStrain();
    auto effectiveStress = dot(D, elasticStrain);

    auto deltaEffectiveStress = tempEffectiveStress - effectiveStress;

    //Compute equivalent strains for stress state slightly greater than the effective stress and smaller than the temp effective stress
    //For slightly more than effective stress
    auto intermediateEffectiveStressPlus = effectiveStress + 0.01 * deltaEffectiveStress;
    computeCoordinates(intermediateEffectiveStressPlus, sigEffective, rhoEffective, thetaEffective);
    double equivStrainPlus = computeEquivalentStrain(sigEffective, rhoEffective, thetaEffective);

    //For slightly less than temp effective stress
    auto intermediateEffectiveStressMinus = effectiveStress + 0.99 * deltaEffectiveStress;
    computeCoordinates(intermediateEffectiveStressMinus, sigEffective, rhoEffective, thetaEffective);
    double tempEquivStrainMinus = computeEquivalentStrain(sigEffective, rhoEffective, thetaEffective);

    //Check for unloading and reloading in the same step
    int unloadingFlag = 0;
    minEquivStrain = equivStrain;

    if ( ( equivStrain > equivStrainPlus && tempEquivStrain > tempEquivStrainMinus ) &&
         ( fabs(equivStrainPlus - equivStrain) > yieldTolDamage / 100. && fabs(tempEquivStrainMinus - tempEquivStrain) > yieldTolDamage / 100. ) ) {
        unloadingFlag = 1;
        //Unloading and reloading takes place. Find the minimum equivalent strain by subincrementing the effective stress increment
        for ( double k = 1.0; k <= 100.0; k = k + 1.0 ) {
            auto intermediateEffectiveStress = effectiveStress + k / 100. * deltaEffectiveStress;
            computeCoordinates(intermediateEffectiveStress, sigEffective, rhoEffective, thetaEffective);
            double midEquivStrain = computeEquivalentStrain(sigEffective, rhoEffective, thetaEffective);

            if ( midEquivStrain <= minEquivStrain ) {
                minEquivStrain = midEquivStrain;
            } else {
                return unloadingFlag;
            }
        }
    }
    return unloadingFlag;
}


double
ConcreteDPM2::giveCurrentRateFactor(GaussPoint *gp) const
{
    if ( this->strengthRateType == 0 ) {
        return 1.;
    }
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );
    return status->giveRateFactor();
}


void
ConcreteDPM2::updateRateFactor(double alpha,
                               double deltaTime,
                               GaussPoint *gp) const
{
    if ( this->strengthRateType == 0 ) {
        return;
    }

    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    //Keep the rate factor constant once damage has started
    if ( status->giveTempDamageTension() > 0. || status->giveTempDamageCompression() > 0. ) {
        return;
    }

    const auto &strain = status->giveTempReducedStrain();

    //Determine the principal values of the strain
    auto principalStrain = StructuralMaterial::computePrincipalValues(from_voigt_strain_6(strain) );

    //Determine max and min value;
    double maxStrain = -1.e20, minStrain = 1.e20;
    for ( int k = 1; k <= principalStrain.giveSize(); k++ ) {
        //maximum
        if ( principalStrain.at(k) > maxStrain ) {
            maxStrain = principalStrain.at(k);
        }

        //minimum
        if ( principalStrain.at(k) < minStrain ) {
            minStrain = principalStrain.at(k);
        }
    }

    //Strain rates in tension and compression. Both are positive for loading.
    double strainRateTension = ( maxStrain - status->giveRateStrain() ) / deltaTime;
    double strainRateCompression = -( minStrain - status->giveRateStrainCompression() ) / deltaTime;
    status->letTempRateStrainBe(maxStrain);
    status->letTempRateStrainCompressionBe(minStrain);

    //Tension according to Model Code 2010. The rate factor is held during unloading.
    double rateFactorTension = status->giveRateFactorTension();
    if ( strainRateTension > 0. ) {
        double strainRateRatioTension = strainRateTension / 1.e-6;
        if ( strainRateTension <= 1.e-6 ) {
            rateFactorTension = 1.;
        } else if ( this->strengthRateType == 1 || strainRateTension < 10. ) {
            rateFactorTension = pow(strainRateRatioTension, 0.018);
        } else {
            rateFactorTension = 0.0062 * pow(strainRateRatioTension, 1. / 3.);
        }
    }

    //Compression according to Model Code 2010. The rate factor is held during unloading.
    double rateFactorCompression = status->giveRateFactorCompression();
    if ( strainRateCompression > 0. ) {
        double strainRateRatioCompression = strainRateCompression / 30.e-6;
        if ( strainRateCompression <= 30.e-6 ) {
            rateFactorCompression = 1.;
        } else if ( this->strengthRateType == 1 || strainRateCompression < 30. ) {
            rateFactorCompression = pow(strainRateRatioCompression, 0.014);
        } else {
            rateFactorCompression = 0.012 * pow(strainRateRatioCompression, 1. / 3.);
        }
    }

    status->letTempRateFactorTensionBe(rateFactorTension);
    status->letTempRateFactorCompressionBe(rateFactorCompression);
    status->letTempRateFactorBe( ( 1. - alpha ) * rateFactorTension + alpha * rateFactorCompression);
}


double
ConcreteDPM2::computeDeltaPlasticStrainNormTension(double tempKappaD, double kappaD, GaussPoint *gp) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    const auto &tempPlasticStrain = status->giveTempPlasticStrain();
    const auto &plasticStrain = status->givePlasticStrain();

    auto deltaPlasticStrain = tempPlasticStrain - plasticStrain;

    double deltaPlasticStrainNorm = 0;

    //Distinguish pre-peak, peak and post-peak

    double factor = 0.;
    if ( tempKappaD < e0 * ( 1. - yieldTolDamage ) ) {
        deltaPlasticStrainNorm = 0.;
    } else if ( tempKappaD > e0 * ( 1. - yieldTolDamage ) && kappaD < e0  * ( 1. - yieldTolDamage ) ) {
        // fraction of the increment beyond e0 (zero if e0 is not reached)
        factor = max(0., 1. - ( e0 - kappaD ) / ( tempKappaD - kappaD ) );
        deltaPlasticStrain *= factor;
        deltaPlasticStrainNorm = computeStrainNorm(deltaPlasticStrain);
    } else {
        deltaPlasticStrainNorm = computeStrainNorm(deltaPlasticStrain);
    }

    return deltaPlasticStrainNorm;
}


double
ConcreteDPM2::computeDeltaPlasticStrainNormCompression(double tempAlpha, double tempKappaD, double kappaD, GaussPoint *gp, const double rho) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    const auto &tempPlasticStrain = status->giveTempPlasticStrain();
    const auto &plasticStrain = status->givePlasticStrain();

    auto deltaPlasticStrain = tempAlpha * ( tempPlasticStrain - plasticStrain );

    double deltaPlasticStrainNorm = 0;

    //Distinguish pre-peak, peak and post-peak
    if ( tempKappaD < e0 * ( 1. - yieldTolDamage ) ) {
        deltaPlasticStrainNorm = 0.;
    } else if ( tempKappaD > e0 * ( 1. - yieldTolDamage ) && kappaD < e0 * ( 1. - yieldTolDamage ) ) {
        double factor = max(0., 1. - ( e0 - kappaD ) / ( tempKappaD - kappaD ) );
        deltaPlasticStrain *= factor;
        deltaPlasticStrainNorm = computeStrainNorm(deltaPlasticStrain);
    } else {
        deltaPlasticStrainNorm = computeStrainNorm(deltaPlasticStrain);
    }

    double tempKappaP = status->giveTempKappaP();
    double yieldHardTwo = computeHardeningTwo(tempKappaP);
    double extraFactor;
    if ( rho < 1.e-16 ) {
        extraFactor = this->ft * yieldHardTwo * sqrt(2. / 3.) / 1.e-16 / sqrt(1. + 2. * pow(this->dilationConst, 2.) );
    } else {
        extraFactor = this->ft * yieldHardTwo * sqrt(2. / 3.) / rho / sqrt(1. + 2. * pow(this->dilationConst, 2.) );
    }

    return deltaPlasticStrainNorm * extraFactor;
}


double
ConcreteDPM2::computeEquivalentStrain(double sig,
                                      double rho,
                                      double theta) const
{
    double rFunction = ( 4. * ( 1. - pow(this->ecc, 2.) ) * pow(cos(theta), 2.) + pow(2. * this->ecc - 1., 2.) ) / ( 2. * ( 1. - pow(this->ecc, 2.) ) * cos(theta) + ( 2. * this->ecc - 1. ) * sqrt(4. * ( 1. - pow(this->ecc, 2.) ) * pow(cos(theta), 2.) + 5. * pow(this->ecc, 2.) - 4. * this->ecc) );

    double pHelp = -this->m * ( rho * rFunction / ( sqrt(6.) * fc ) + sig / fc );

    double qHelp = -3. / 2. * pow(rho, 2.) / pow(this->fc, 2.);

    double help = -0.5 * pHelp + sqrt(pow(pHelp, 2.) / 4. - qHelp);

    double tempEquivStrain = 0.;
    if ( help > 0 ) {
        tempEquivStrain = help * e0;
    }
    return tempEquivStrain;
}


double
ConcreteDPM2::computeDamageParamTension(double equivStrain, double kappaOne, double kappaTwo, double le, double omegaOld, double rateFactor, GaussPoint *gp) const
{
    double omega = 0.;

    //So that damage does not turn out to be negative if function is entered for equivstrains smaller thatn e0.
    double ftTemp = this->ft * ( 1. - yieldTolDamage );

    double wfMod = this->wf;
    double wfOneMod = this->wfOne;

    // Dividing the strains by the rate factor increases the fracture energy by rateFactor^2.
    // wf is scaled so that it increases by rateFactor^n instead.
    if ( this->strengthRateType > 0 ) {
        wfMod *= pow(rateFactor, this->energyRateExponent - 2.);
        wfOneMod *= pow(rateFactor, this->energyRateExponent - 2.);
    }

    double help;
    if ( equivStrain > e0 * ( 1. - yieldTolDamage ) ) {
        if ( softeningType == 0 ) { //linear
            omega = ( this->eM * equivStrain * wfMod - ftTemp * wfMod + ftTemp * kappaOne * le ) /
                    ( this->eM * equivStrain * wfMod - ftTemp * le * kappaTwo );
        } else if ( softeningType == 1 ) { //bilinear: Calculate damage parameter for both parts of bilinear curve  and check which fulfils limits.
            omega = ( this->eM * equivStrain * wfOneMod - ftTemp * wfOneMod - ( this->ftOne - ftTemp ) * kappaOne * le ) /
                    ( this->eM * equivStrain * wfOneMod + ( this->ftOne - ftTemp ) * le * kappaTwo );
            help = le * kappaOne + le * omega * kappaTwo;

            if ( help >= 0. && help < wfOneMod ) {
                return omega;
            }

            omega = ( this->eM * equivStrain * ( wfMod - wfOneMod ) - this->ftOne * ( wfMod - wfOneMod ) +
                      this->ftOne * kappaOne * le  - this->ftOne * wfOneMod ) /
                    ( this->eM * equivStrain * ( wfMod - wfOneMod )  - this->ftOne * le * kappaTwo );
            help = le * kappaOne + le * omega * kappaTwo;

            if ( help > wfOneMod && help < wfMod ) {
                return omega;
            }
        } else if ( softeningType == 2 ) { //exponential: Iterative solution
            omega = 1.; //Initial guess
            double residual = 0.;
            double dResidualDOmega = 0.;
            int nite = 0;

            do {
                nite++;

                residual  = ( 1 - omega ) * this->eM * equivStrain - ftTemp * exp(-le * ( omega * kappaTwo + kappaOne ) / wfMod);
                dResidualDOmega = -this->eM * equivStrain + ftTemp * le * kappaTwo / wfMod * exp(-le * ( omega * kappaTwo + kappaOne ) / wfMod);

                omega -= residual / dResidualDOmega;
                if ( nite > newtonIter ) {
                    OOFEM_ERROR("algorithm not converging");
                }
            } while ( fabs(residual / ftTemp) >= 1.e-8 );
        }
    } else {
        omega = 0.;
    }


    if ( omega > 1. ) {
        omega = 1.;
    }

    if ( omega < 0. || omega < omegaOld ) {
        omega = omegaOld;
    }


    return omega;
}

double
ConcreteDPM2::computeDamageParamCompression(double equivStrain, double kappaOne, double kappaTwo, double omegaOld, double rateFactor) const
{
    if ( this->damageFlag == 3 ) {
        return 0.;
    }

    double ftTemp = this->ft * ( 1. - yieldTolDamage );
    double efCompressionMod = this->efCompression;

    // See computeDamageParamTension
    if ( this->strengthRateType > 0 ) {
        efCompressionMod *= pow(rateFactor, this->energyRateExponent - 2.);
    }

    double omega = 1.;
    int nite = 0;
    double residual = 0.;
    double dResidualDOmega = 0.;

    if ( equivStrain > e0 * ( 1. - yieldTolDamage ) ) {
        do {
            nite++;

            residual = ( 1. - omega ) * this->eM * equivStrain - ftTemp * exp(-( kappaOne + omega * kappaTwo ) / efCompressionMod);
            dResidualDOmega = -this->eM * equivStrain + ftTemp * kappaTwo / efCompressionMod * exp(-( kappaOne + omega * kappaTwo ) / efCompressionMod);

            omega -= residual / dResidualDOmega;
            if ( nite > newtonIter ) {
                OOFEM_ERROR("algorithm not converging");
            }
        } while ( fabs(residual / ft) >= 1.e-8 );
    } else {
        omega = 0.;
    }

    if ( omega > 1. ) {
        omega = 1.;
    }
    if ( omega < omegaOld || omega < 0. ) {
        omega = omegaOld;
    }

    return omega;
}



void
ConcreteDPM2::initDamaged(double kappaD,
                          const FloatArrayF< 6 > &strain,
                          GaussPoint *gp) const
{
    if ( kappaD <= e0 * ( 1. - yieldTolDamage ) ) {
        return;
    }

    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    if ( helem > 0. ) {
        status->setLe(helem);
    } else if ( status->giveDamageTension() == 0. && status->giveDamageCompression() == 0. ) {
        //auto [principalStrains, principalDir] = computePrincipalValDir(from_voigt_strain(strain)); // c++17
        auto tmp = computePrincipalValDir(from_voigt_strain_6(strain) );
        auto principalStrains = tmp.first;
        auto principalDir = tmp.second;

        // find index of max positive principal strain
        int indx = 1;
        for ( int i = 2; i <= 3; i++ ) {
            if ( principalStrains.at(i) > principalStrains.at(indx) ) {
                indx = i;
            }
        }

        FloatArray crackPlaneNormal(3);
        for ( int i = 1; i <= 3; i++ ) {
            crackPlaneNormal.at(i) = principalDir.at(i, indx);
        }

        // evaluate the projected element size
        double le = gp->giveElement()->giveCharacteristicLength(crackPlaneNormal);
        if ( le == 0. ) {
            le = gp->giveElement()->computeMeanSize();
        }

        // store le in the corresponding status
        status->setLe(le);
    } else if ( status->giveLe() == 0. ) {
        // this happens if the status is initialized from a file
        // with nonzero damage
        // le determined as square root of element area or cube root of el. volume
        double le = gp->giveElement()->computeMeanSize();
        status->setLe(le);
    }
}


double
ConcreteDPM2::computeDuctilityMeasureDamage(GaussPoint *gp, const double sig, const double rho) const
{
    //1./sqrt(6.)=0.40824829
    double alphaZero = 0.40824829;

    double Rs = 0;
    if ( sig < 0. ) {
        if ( rho > 1.e-16 ) {
            Rs = -sig / ( alphaZero * rho );
        } else { //Need to set a dummy valye
            Rs = -sig * 1.e16 / alphaZero;
        }
    } else {
        Rs = 0;
    }

    return 1. + ( this->ASoft - 1. ) * pow(Rs, this->BSoft); // ductilityMeasure
}


FloatArrayF< 6 >
ConcreteDPM2::performPlasticityReturn(GaussPoint *gp, const FloatMatrixF< 6, 6 > &D, const FloatArrayF< 6 > &unscaledStrain) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    // Strengths are scaled by the rate factor by performing the return for the strains and
    // plastic strains divided by it and multiplying the resulting stress by it.
    double rateFactor = giveCurrentRateFactor(gp);
    const auto strain = unscaledStrain / rateFactor;

    ConcreteDPM2_ReturnResult returnResult = RR_Unknown;
    ConcreteDPM2_ReturnType returnType = RT_Unknown;

    //get plastic strain and kappa
    auto tempPlasticStrain = status->givePlasticStrain() / rateFactor;
    double tempKappaP = status->giveKappaP();

    //this theta computed here should stay constant for the rest of procedure.

    const auto oldStrain = status->giveReducedStrain() / rateFactor;

    // introduce a strange subincrementation flag
    int subIncrementFlag = 0;

    double apexStress = 0.;
    int subincrementcounter = 0;
    //Attempt to implement subincrementation
    // initialize variables
    subIncrementFlag = 0;
    auto convergedStrain = oldStrain;
    auto tempStrain = strain;
    auto deltaStrain = strain - oldStrain;

    // Substeps of equal size dt (fraction of the increment). Start at the level needed
    // earlier in this step, so the path does not switch between global iterations.
    // The level kept is limited to maxStickyLevel. Smaller substeps are used where needed, but grow
    // back afterwards. A level above maxLevel counts as failure, which bounds the number of substeps.
    const int maxStickyLevel = 10;
    const int maxLevel = 30;
    int level = status->giveSubdivisionDepth();
    status->setStartDepth(level);
    double dt = ldexp(1., -level);
    double tConv = 0.;
    if ( level > 0 ) {
        subIncrementFlag = 1;
        deltaStrain *= dt;
        tempStrain = convergedStrain + deltaStrain;
    }

    FloatArrayF< 6 >effectiveStress;

    //To get into the loop
    returnResult = RR_NotConverged;
    while ( returnResult == RR_NotConverged || subIncrementFlag == 1 ) {
        auto elasticStrain = tempStrain - tempPlasticStrain;

        effectiveStress = dot(D, elasticStrain);

        double sig, rho, theta;
        computeCoordinates(effectiveStress, sig, rho, theta);
        double yieldValue = computeYieldValue(sig, rho, theta, tempKappaP);

        apexStress = 0.;

        if ( yieldValue > 0. ) {
            checkForVertexCase(apexStress, returnType, sig, tempKappaP, gp);
            if ( returnType == RT_Tension || returnType == RT_Compression ) {
                tempKappaP = performVertexReturn(effectiveStress, returnResult, returnType, apexStress, tempKappaP, gp);
                status->letTempKappaPBe(tempKappaP);
                if ( returnType == RT_Tension ) {
                    status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_VertexTension);
                } else if ( returnType == RT_Compression )      {
                    status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_VertexCompression);
                }
            }
            if ( returnType == RT_Regular ) {
                tempKappaP = performRegularReturn(effectiveStress, returnResult, returnType, tempKappaP, gp, theta);
                status->letTempKappaPBe(tempKappaP);
            }
        } else if ( subIncrementFlag == 1 ) {
            // Elastic subincrement: accept it and continue with the same substep size.
            // The plastic strain of previous subincrements is kept.
            subincrementcounter = 0;
            returnResult = RR_NotConverged;
            convergedStrain = tempStrain;
            tConv += dt;
            if ( level > maxStickyLevel ) {
                dt *= 2.;
                level--;
            }
            dt = min(dt, 1. - tConv);
            if ( tConv >= 1. ) {
                // last substep: finish as an elastic step below
                subIncrementFlag = 0;
                tempStrain = strain;
            } else {
                tempStrain = oldStrain + ( strain - oldStrain ) * min(tConv + dt, 1.);
                deltaStrain = tempStrain - convergedStrain;
            }
            continue;
        } else {
            // Elastic (remaining) step: keep the current plastic strain
            returnResult = RR_Converged;
            status->letDeltaLambdaBe(0.);
            status->letTempPlasticStrainBe(tempPlasticStrain * rateFactor);
            status->letTempKappaPBe(tempKappaP);
            break;
        }

        if ( returnResult == RR_NotConverged ) {
            subincrementcounter++;
            if ( subincrementcounter > 10 || level >= maxLevel ) {
                OOFEM_LOG_INFO("Unstable element %d \n", gp->giveElement()->giveGlobalNumber() );
                OOFEM_LOG_INFO("Old strain vector %g %g %g %g %g %g  \n", oldStrain.at(1), oldStrain.at(2), oldStrain.at(3), oldStrain.at(4), oldStrain.at(5), oldStrain.at(6) );

                const auto help = status->giveTempPlasticStrain() / rateFactor;
                OOFEM_LOG_INFO("Old plastic strain vector %g %g %g %g %g %g  \n", help.at(1), help.at(2), help.at(3), help.at(4), help.at(5), help.at(6) );
                OOFEM_LOG_INFO("New strain vector %g %g %g %g %g %g  \n", strain.at(1), strain.at(2), strain.at(3), strain.at(4), strain.at(5), strain.at(6) );

                computeCoordinates(effectiveStress, sig, rho, theta);
                double sig1, rho1, theta1;
                auto help1 = dot(D, oldStrain - help);
                computeCoordinates(help1, sig1, rho1, theta1);
                yieldValue = computeYieldValue(sig, rho, theta, tempKappaP);
                OOFEM_LOG_INFO("OLD Sig %g rho %g theta %g  \n", sig1, rho1, theta1);
                OOFEM_LOG_INFO("NEW Sig %g rho %g theta %g  \n", sig, rho, theta);
                if ( returnType == RT_Tension || returnType == RT_Compression ) {
                    OOFEM_LOG_INFO("Vertex case apexstress %g\n", apexStress);
                } else {
                    OOFEM_LOG_INFO("Regular case %g \n", 15.18);
                }
                OOFEM_LOG_INFO("KappaP old %g new %g yieldfun %g\n", status->giveTempKappaP(), tempKappaP, yieldValue);
                // Mark the element for deletion and continue instead of aborting the whole analysis.
                OOFEM_LOG_INFO("ConcreteDPM2::performPlasticityReturn: element %d deleted, plastic return did not converge.\n", gp->giveElement()->giveNumber() );
                status->setTempDeletionFlag(1);
                for ( int k = 0; k < 6; k++ ) {
                    effectiveStress.at(k + 1) = 0.;
                }
                return effectiveStress;
            } else if ( subincrementcounter > 9 && tempKappaP < 1. ) {
                tempKappaP = 1.;
                status->letTempKappaPBe(tempKappaP);
            }

            subIncrementFlag = 1;
            deltaStrain *= 0.5;
            tempStrain = convergedStrain + deltaStrain;
            dt *= 0.5;
            level++;
            status->setSubdivisionDepth(max(status->giveSubdivisionDepth(), min(level, maxStickyLevel) ) );
        } else if ( returnResult == RR_Converged && subIncrementFlag == 0 ) {
            auto C = inv(D); // compliance
            elasticStrain = dot(C, effectiveStress);
            tempPlasticStrain = strain - elasticStrain;
            status->letTempPlasticStrainBe(tempPlasticStrain * rateFactor);
        } else if ( returnResult == RR_Converged && subIncrementFlag == 1 ) {
            subincrementcounter = 0;
            auto C = inv(D); // compliance
            elasticStrain = dot(C, effectiveStress);
            tempPlasticStrain = tempStrain - elasticStrain;
            status->letTempPlasticStrainBe(tempPlasticStrain * rateFactor);

            convergedStrain = tempStrain;
            tConv += dt;
            if ( level > maxStickyLevel ) {
                dt *= 2.;
                level--;
            }
            dt = min(dt, 1. - tConv);
            if ( tConv >= 1. ) {
                // last substep converged
                subIncrementFlag = 0;
            } else {
                // continue with the same substep size
                returnResult = RR_NotConverged;
                double tNext = min(tConv + dt, 1.);
                tempStrain = tNext < 1. ? oldStrain + ( strain - oldStrain ) * tNext : strain;
                deltaStrain = tempStrain - convergedStrain;
            }
        }
    }

    return effectiveStress * rateFactor;
}

void
ConcreteDPM2::checkForVertexCase(double &answer,
                                 ConcreteDPM2_ReturnType &returnType,
                                 double sig,
                                 double tempKappa,
                                 GaussPoint *gp) const
{
    //auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    answer = 0.;
    if ( sig > 0. ) {
        returnType = RT_Tension;
    } else if ( sig < 0. &&  tempKappa < 1. ) {
        returnType = RT_Compression;
    } else {
        returnType = RT_Regular;
    }
}


double
ConcreteDPM2::performVertexReturn(FloatArrayF< 6 > &effectiveStress,
                                  ConcreteDPM2_ReturnResult &returnResult,
                                  ConcreteDPM2_ReturnType &returnType,
                                  double apexStress, double tempKappaP,
                                  GaussPoint *gp) const
{
    //auto [deviatoricStressTrial, sigTrial] = computeDeviatoricVolumetricSplit(effectiveStress); // c++17
    auto tmp = computeDeviatoricVolumetricSplit(effectiveStress);
    auto deviatoricStressTrial = tmp.first;
    auto sigTrial = tmp.second;

    //auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    double rhoTrial = computeSecondCoordinate(deviatoricStressTrial);

    double kappaInitial = tempKappaP;

    double sig2 = apexStress;

    tempKappaP = computeTempKappa(kappaInitial, sigTrial, rhoTrial, sigTrial);

    double yieldValue = computeYieldValue(sigTrial, 0., 0., tempKappaP);

    tempKappaP = computeTempKappa(kappaInitial, sigTrial, rhoTrial, sig2);

    double yieldValueMid = computeYieldValue(sig2, 0., 0., tempKappaP);

    if ( yieldValue * yieldValueMid >= 0. ) {
        returnType = RT_Regular;
        returnResult = RR_NotConverged;
        return kappaInitial;
    }

    double dSig, sigAnswer;
    if ( yieldValue < 0.0 ) {
        dSig = sig2 - sigTrial;
        sigAnswer = sig2;
    } else {
        dSig = sigTrial - sig2;
        sigAnswer = sig2;
    }

    for ( int j = 0; j < 250; j++ ) {
        dSig = 0.5 * dSig;

        double sigMid = sigAnswer + dSig;


        tempKappaP = computeTempKappa(kappaInitial, sigTrial, rhoTrial, sigMid);

        yieldValueMid = computeYieldValue(sigMid, 0., 0., tempKappaP);

        if ( yieldValueMid <= 0. ) {
            sigAnswer = sigMid;
        }

        if ( fabs(yieldValueMid) < yieldTol && yieldValueMid <= 0. ) {
            double ratioPotential =
                computeRatioPotential(sigAnswer,  0, tempKappaP);


            double ratioTrial = rhoTrial / ( sigTrial - sigAnswer );

            if ( ( ( ( ratioPotential >= ratioTrial ) && returnType == RT_Tension ) ) ||
                 ( ( ratioPotential <= ratioTrial ) && returnType == RT_Compression ) ) {
                for ( int i = 0; i < 3; i++ ) {
                    effectiveStress.at(i + 1) = sigAnswer;
                }

                for ( int i = 3; i < 6; i++ ) {
                    effectiveStress.at(i + 1) = 0.;
                }
                returnResult = RR_Converged;
                return tempKappaP;
            } else {
                returnType = RT_Regular;
                returnResult = RR_NotConverged;
                return kappaInitial;
            }
        }
    }

    for ( int i = 0; i < 3; i++ ) {
        effectiveStress.at(i + 1) = sigAnswer;
    }

    for ( int i = 3; i < 6; i++ ) {
        effectiveStress.at(i + 1) = 0.;
    }
    returnResult = RR_Converged;

    OOFEM_WARNING("Perform vertex return not converged!\n");

    return tempKappaP;
}


double
ConcreteDPM2::computeTempKappa(double kappaInitial,
                               double sigTrial,
                               double rhoTrial,
                               double sig) const
{
    //This function is called, if stress state is in vertex case
    double equivalentDeltaPlasticStrain = sqrt(1. / 9. * pow( ( sigTrial - sig ) / ( kM ), 2. ) +
                                               pow(rhoTrial / ( 2. * gM ), 2.) );

    double thetaVertex = M_PI / 3.;
    double ductilityMeasure = computeDuctilityMeasure(sig, 0., thetaVertex);

    return kappaInitial + equivalentDeltaPlasticStrain / ductilityMeasure;
}


double
ConcreteDPM2::computeDuctilityMeasure(double sig,
                                      double rho,
                                      double theta) const
{
    double thetaConst = pow(2. * cos(theta), 2.);
    double ductilityMeasure;
    double x = -( sig + fc / 3 ) / fc;
    if ( x < 0. ) {
        /*Introduce exponential help function which results in a smooth
         * transition. */
        double EHard = BHard - DHard;
        double FHard = ( BHard - DHard ) * CHard / ( AHard - BHard );
        ductilityMeasure = ( EHard * exp(x / FHard) + DHard ) / thetaConst;
    } else {
        ductilityMeasure = ( AHard + ( BHard - AHard ) * exp(-x / ( CHard ) ) ) / thetaConst;
    }

    return ductilityMeasure;
}


double
ConcreteDPM2::computeRatioPotential(double sig,
                                    double rho,
                                    double tempKappa) const
{
    //compute yieldHard and yieldSoft
    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);

    //Compute dilation parameter
    double AGParam = 3. * this->ft * yieldHardTwo / this->fc + this->m / 2.;
    double BGParam =
        yieldHardTwo * ( 1. + this->ft / this->fc ) / 3. /
        ( log(AGParam) + log(this->dilationConst + 1.) - log(2. * this->dilationConst - 1.) - log(3. * yieldHardTwo + this->m / 2.) );

    double R = ( sig - this->ft * yieldHardTwo / 3. ) / ( this->fc * BGParam );
    double mQ = AGParam * exp(R);

    double Bl = sig / fc + rho / ( fc * sqrt(6.) );

    double Al = ( 1. - yieldHardOne ) * pow(Bl, 2.) + sqrt(3. / 2.) * rho / fc;

    double dgdsig = 4. * ( 1. - yieldHardOne ) / fc * Al * Bl + pow(yieldHardOne, 2.) * mQ / fc;

    double dgdrho = Al / ( sqrt(6.) * fc ) * ( 4. * ( 1. - yieldHardOne ) * Bl + 6. ) +

                    m * pow(yieldHardOne, 2.) / ( sqrt(6.) * fc );

    return dgdrho / dgdsig * 3. * ( 1. - 2. * nu ) / ( 1. + nu );
}


double
ConcreteDPM2::performRegularReturn(FloatArrayF< 6 > &effectiveStress,
                                   ConcreteDPM2_ReturnResult &returnResult,
                                   ConcreteDPM2_ReturnType &returnType,
                                   double kappaP,
                                   GaussPoint *gp,
                                   double theta) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    //Define stressVariables
    double trialSig, trialRho;

    auto trialStress = effectiveStress;

    //compute invariants from stress state
    //auto [deviatoricTrialStress, trialSig] = computeDeviatoricVolumetricSplit(trialStress); // c++17
    auto tmp = computeDeviatoricVolumetricSplit(trialStress);
    auto deviatoricTrialStress = tmp.first;
    trialSig = tmp.second;
    trialRho = computeSecondCoordinate(deviatoricTrialStress);

    double sig = trialSig;
    double rho = trialRho;

    // Starting guess:
    double tempKappaP = kappaP;

    // Look at the magnitudes of the residuals. You have to scale the yieldValue down.
    double yieldValue = computeYieldValue(sig, rho, theta, tempKappaP);

    //initialise unknowns
    FloatArray unknowns;
    FloatArray residuals;
    residuals.resize(4);
    residuals.at(4) = yieldValue;  //store in the last element of the array
    unknowns.resize(4);
    unknowns.at(1) = trialSig;
    unknowns.at(2) = trialRho;
    unknowns.at(3) = tempKappaP;
    unknowns.at(4) = 0.;

    double deltaLambda = 0.;
    double normOfResiduals  = 1.; //just to get into the loop

    // N.R. iteration for finding the correct plastic return which is found when the norm of the residuals are equal to zero

    int iterationCount = 0;
    while ( normOfResiduals > yieldTol   ) {
        iterationCount++;
        if ( iterationCount == newtonIter ) {
            returnResult = RR_NotConverged;

            return kappaP;
        }

        auto residualsNorm = residuals;
        //Normalize residuals. Think about it more.
        residualsNorm.at(1) /= this->kM;
        residualsNorm.at(2) /= 2. * this->gM;

        normOfResiduals = norm(residualsNorm);

        if ( std::isnan(normOfResiduals) ) {
            returnResult = RR_NotConverged;
            return kappaP;
        }

        if ( normOfResiduals > yieldTol  ) {
            // Test to run newton iteration using inverse of Jacobian
            auto jacobian = computeJacobian(sig, rho, theta, tempKappaP, deltaLambda, gp);

            try {
                auto deltaIncrement = solve( jacobian, FloatArrayF< 4 >(residuals) );
                unknowns -= deltaIncrement;
            } catch ( ... ) {
                returnResult = RR_NotConverged;
                return kappaP;
            }

            unknowns.at(2) = max(unknowns.at(2), 0.); //Keep rho greater than zero!
            unknowns.at(3) = max(unknowns.at(3), kappaP); //Keep deltaKappa greater than zero!
            unknowns.at(4) = max(unknowns.at(4), 0.); //Keep deltaLambda greater than zero!

            //compute residuals
            sig = unknowns.at(1);
            rho = unknowns.at(2);
            tempKappaP = unknowns.at(3);
            deltaLambda = unknowns.at(4);

            /* Compute the mVector holding the derivatives of the g function and the hardening function*/
            auto dGDInv = computeDGDInv(sig, rho, tempKappaP);
            double dKappaDDeltaLambda = computeDKappaDDeltaLambda(sig, rho, theta, tempKappaP);

            residuals.at(1) = sig - trialSig + this->kM * deltaLambda * dGDInv.at(1);
            residuals.at(2) = rho - trialRho + ( 2. * this->gM ) * deltaLambda * dGDInv.at(2);
            residuals.at(3) = -tempKappaP + kappaP + deltaLambda * dKappaDDeltaLambda;
            residuals.at(4) = computeYieldValue(sig, rho, theta, tempKappaP);
        }
    }


    //compute the principal directions of the stress
    //auto [helpStress, stressPrincipalDir] = StructuralMaterial :: computePrincipalValDir(from_voigt_stress(trialStress)); // c++17
    auto tmpEig = StructuralMaterial::computePrincipalValDir( from_voigt_stress_6(trialStress) );
    auto stressPrincipalDir = tmpEig.second;

    FloatArrayF< 6 >stressPrincipal;
    stressPrincipal [ 0 ] = sig + sqrt(2. / 3.) * rho * cos(theta);
    stressPrincipal [ 1 ] = sig + sqrt(2. / 3.) * rho * cos(theta - 2. * M_PI / 3.);
    stressPrincipal [ 2 ] = sig + sqrt(2. / 3.) * rho * cos(theta + 2. * M_PI / 3.);
    effectiveStress = transformStressVectorTo(stressPrincipalDir, stressPrincipal, 1);
    returnResult = RR_Converged;

    //Store deltaLambda in status
    status->letDeltaLambdaBe(deltaLambda);

    return tempKappaP;
}


double
ConcreteDPM2::performPlasticityReturn1d(GaussPoint *gp, double unscaledStrain) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    // Strengths are scaled by the rate factor, see performPlasticityReturn
    double rateFactor = giveCurrentRateFactor(gp);
    double strain = unscaledStrain / rateFactor;

    ConcreteDPM2_ReturnResult returnResult = RR_Unknown;

    double tempPlasticStrain = status->givePlasticStrain().at(1) / rateFactor;
    // lateral plastic strain (stored in components yy and zz), needed for the hardening and damage laws
    double tempLateralPlasticStrain = status->givePlasticStrain().at(2) / rateFactor;
    double tempKappaP = status->giveKappaP();

    double oldStrain = status->giveReducedStrain().at(1) / rateFactor;

    int subIncrementFlag = 0;
    int subincrementcounter = 0;
    double convergedStrain = oldStrain;
    double tempStrain = strain;
    double deltaStrain = strain - oldStrain;

    // Substeps of equal size dt (fraction of the increment). Start at the level needed
    // earlier in this step, so the path does not switch between global iterations.
    // The level kept is limited to maxStickyLevel. Smaller substeps are used where needed, but grow
    // back afterwards. A level above maxLevel counts as failure, which bounds the number of substeps.
    const int maxStickyLevel = 10;
    const int maxLevel = 30;
    int level = status->giveSubdivisionDepth();
    status->setStartDepth(level);
    double dt = ldexp(1., -level);
    double tConv = 0.;
    if ( level > 0 ) {
        subIncrementFlag = 1;
        deltaStrain *= dt;
        tempStrain = convergedStrain + deltaStrain;
    }

    double effectiveStress = 0.;

    returnResult = RR_NotConverged;
    while ( returnResult == RR_NotConverged || subIncrementFlag == 1 ) {
        double elasticStrain = tempStrain - tempPlasticStrain;
        effectiveStress = this->eM * elasticStrain;

        double sig, rho, theta;
        computeTrialCoordinates1d(effectiveStress, sig, rho, theta);
        double yieldValue = computeYieldValue(sig, rho, theta, tempKappaP);

        if ( yieldValue > 0. ) {
            // No vertex case in 1D: always a regular return.
            tempKappaP = performRegularReturn1d(effectiveStress, returnResult, tempKappaP, gp);
            status->letTempKappaPBe(tempKappaP);
        } else if ( subIncrementFlag == 1 ) {
            // Elastic subincrement: accept it and continue with the same substep size.
            subincrementcounter = 0;
            returnResult = RR_NotConverged;
            convergedStrain = tempStrain;
            tConv += dt;
            if ( level > maxStickyLevel ) {
                dt *= 2.;
                level--;
            }
            dt = min(dt, 1. - tConv);
            if ( tConv >= 1. ) {
                // last substep: finish as an elastic step below
                subIncrementFlag = 0;
                tempStrain = strain;
            } else {
                tempStrain = oldStrain + ( strain - oldStrain ) * min(tConv + dt, 1.);
                deltaStrain = tempStrain - convergedStrain;
            }
            continue;
        } else {
            returnResult = RR_Converged;
            status->letDeltaLambdaBe(0.);
            FloatArrayF< 6 >plasticStrain;
            plasticStrain.at(1) = tempPlasticStrain * rateFactor;
            plasticStrain.at(2) = plasticStrain.at(3) = tempLateralPlasticStrain * rateFactor;
            status->letTempPlasticStrainBe(plasticStrain);
            status->letTempKappaPBe(tempKappaP);
            break;
        }

        if ( returnResult == RR_NotConverged ) {
            subincrementcounter++;
            if ( subincrementcounter > 10 || level >= maxLevel ) {
                OOFEM_LOG_INFO("ConcreteDPM2::performPlasticityReturn1d: element %d deleted, plastic return did not converge.\n", gp->giveElement()->giveNumber() );
                status->setTempDeletionFlag(1);
                return 0.;
            } else if ( subincrementcounter > 9 && tempKappaP < 1. ) {
                tempKappaP = 1.;
                status->letTempKappaPBe(tempKappaP);
            }

            subIncrementFlag = 1;
            deltaStrain *= 0.5;
            tempStrain = convergedStrain + deltaStrain;
            dt *= 0.5;
            level++;
            status->setSubdivisionDepth(max(status->giveSubdivisionDepth(), min(level, maxStickyLevel) ) );
        } else if ( returnResult == RR_Converged && subIncrementFlag == 0 ) {
            double elasticStrainNew = effectiveStress / this->eM;
            tempPlasticStrain = strain - elasticStrainNew;
            tempLateralPlasticStrain += status->giveDeltaLambda() * computeLateralFlow1d(effectiveStress, tempKappaP);
            FloatArrayF< 6 >plasticStrain;
            plasticStrain.at(1) = tempPlasticStrain * rateFactor;
            plasticStrain.at(2) = plasticStrain.at(3) = tempLateralPlasticStrain * rateFactor;
            status->letTempPlasticStrainBe(plasticStrain);
            status->letTempKappaPBe(tempKappaP);
        } else if ( returnResult == RR_Converged && subIncrementFlag == 1 ) {
            subincrementcounter = 0;
            double elasticStrainNew = effectiveStress / this->eM;
            tempPlasticStrain = tempStrain - elasticStrainNew;
            tempLateralPlasticStrain += status->giveDeltaLambda() * computeLateralFlow1d(effectiveStress, tempKappaP);
            FloatArrayF< 6 >plasticStrain;
            plasticStrain.at(1) = tempPlasticStrain * rateFactor;
            plasticStrain.at(2) = plasticStrain.at(3) = tempLateralPlasticStrain * rateFactor;
            status->letTempPlasticStrainBe(plasticStrain);
            status->letTempKappaPBe(tempKappaP);

            convergedStrain = tempStrain;
            tConv += dt;
            if ( level > maxStickyLevel ) {
                dt *= 2.;
                level--;
            }
            dt = min(dt, 1. - tConv);
            if ( tConv >= 1. ) {
                // last substep converged
                subIncrementFlag = 0;
            } else {
                // continue with the same substep size
                returnResult = RR_NotConverged;
                double tNext = min(tConv + dt, 1.);
                tempStrain = tNext < 1. ? oldStrain + ( strain - oldStrain ) * tNext : strain;
                deltaStrain = tempStrain - convergedStrain;
            }
        }
    }

    return effectiveStress * rateFactor;
}


double
ConcreteDPM2::performRegularReturn1d(double &effectiveStress,
                                     ConcreteDPM2_ReturnResult &returnResult,
                                     double kappaP,
                                     GaussPoint *gp) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    double trialStress = effectiveStress;
    double sigma = trialStress;
    double tempKappaP = kappaP;

    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    double yieldValue = computeYieldValue(sig, rho, theta, tempKappaP);

    // unknowns [sigma, kappaP, deltaLambda]
    FloatArray unknowns(3);
    FloatArray residuals(3);
    unknowns.at(1) = sigma;
    unknowns.at(2) = tempKappaP;
    unknowns.at(3) = 0.;
    residuals.at(3) = yieldValue;

    double deltaLambda = 0.;
    double normOfResiduals = 1.;

    int iterationCount = 0;
    while ( normOfResiduals > yieldTol ) {
        iterationCount++;
        if ( iterationCount == newtonIter ) {
            returnResult = RR_NotConverged;
            return kappaP;
        }

        auto residualsNorm = residuals;
        residualsNorm.at(1) /= this->eM;

        normOfResiduals = norm(residualsNorm);

        if ( std::isnan(normOfResiduals) ) {
            returnResult = RR_NotConverged;
            return kappaP;
        }

        if ( normOfResiduals > yieldTol ) {
            auto jacobian = compute1dJacobian(sigma, tempKappaP, deltaLambda);

            try {
                auto deltaIncrement = solve( jacobian, FloatArrayF< 3 >(residuals) );
                unknowns -= deltaIncrement;
            } catch ( ... ) {
                returnResult = RR_NotConverged;
                return kappaP;
            }

            unknowns.at(2) = max(unknowns.at(2), kappaP); //Keep deltaKappa greater than zero!
            unknowns.at(3) = max(unknowns.at(3), 0.);     //Keep deltaLambda greater than zero!

            sigma = unknowns.at(1);
            tempKappaP = unknowns.at(2);
            deltaLambda = unknowns.at(3);
            computeTrialCoordinates1d(sigma, sig, rho, theta);

            residuals.at(1) = sigma - trialStress + this->eM * deltaLambda * computeDGDInv1d(sigma, tempKappaP);
            residuals.at(2) = -tempKappaP + kappaP + deltaLambda * computeDKappaDDeltaLambda1d(sigma, tempKappaP);
            residuals.at(3) = computeYieldValue(sig, rho, theta, tempKappaP);
        }
    }

    effectiveStress = sigma;
    returnResult = RR_Converged;

    status->letDeltaLambdaBe(deltaLambda);

    return tempKappaP;
}


FloatMatrixF< 4, 4 >
ConcreteDPM2::computeJacobian(double sig,
                              double rho,
                              double theta,
                              double kappa,
                              double deltaLambda,
                              GaussPoint *gp) const
{
    auto dFDInv = computeDFDInv(sig, rho, theta, kappa);
    auto dGDInv = computeDGDInv(sig, rho, kappa);
    auto dDGDDInv = computeDDGDDInv(sig, rho, kappa);

    double dKappaDDeltaLambda = computeDKappaDDeltaLambda(sig, rho, theta, kappa);
    double dFDKappa = computeDFDKappa(sig, rho, theta, kappa);

    auto dDGDInvDKappa = computeDDGDInvDKappa(sig, rho, kappa);

    double dDKappaDDeltaLambdaDKappa = computeDDKappaDDeltaLambdaDKappa(sig, rho, theta, kappa);
    auto dDKappaDDeltaLambdaDInv = computeDDKappaDDeltaLambdaDInv(sig, rho, theta, kappa);

    FloatMatrixF< 4, 4 >answer;
    /* Compute matrix*/
    answer.at(1, 1) = 1. + this->kM * deltaLambda * dDGDDInv.at(1, 1);
    answer.at(1, 2) = this->kM * deltaLambda * dDGDDInv.at(1, 2);
    answer.at(1, 3) = this->kM * deltaLambda * dDGDInvDKappa.at(1);
    answer.at(1, 4) = this->kM * dGDInv.at(1);
    /**/
    answer.at(2, 1) = 2. * this->gM * deltaLambda * dDGDDInv.at(2, 1);
    answer.at(2, 2) = 1. + 2. * this->gM * deltaLambda * dDGDDInv.at(2, 2);
    answer.at(2, 3) = 2. * this->gM * deltaLambda * dDGDInvDKappa.at(2);
    answer.at(2, 4) = 2. * this->gM * dGDInv.at(2);
    /**/
    answer.at(3, 1) = deltaLambda * dDKappaDDeltaLambdaDInv.at(1);
    answer.at(3, 2) = deltaLambda * dDKappaDDeltaLambdaDInv.at(2);
    answer.at(3, 3) = deltaLambda * dDKappaDDeltaLambdaDKappa - 1.;
    answer.at(3, 4) = dKappaDDeltaLambda;
    /**/
    answer.at(4, 1) = dFDInv.at(1);
    answer.at(4, 2) = dFDInv.at(2);
    answer.at(4, 3) = dFDKappa;
    answer.at(4, 4) = 0.;
    return answer;
}


// ===================================================================
// 1D (uniaxial) implementation
// ===================================================================

void
ConcreteDPM2::computeTrialCoordinates1d(double stress, double &sig, double &rho, double &theta) const
{
    // Uniaxial stress: tensile meridian (theta = 0) in tension, compressive meridian (theta = pi/3) in compression.
    sig = stress / 3.;
    rho = fabs(stress) * sqrt(2. / 3.);
    theta = ( stress >= 0. ) ? 0. : M_PI / 3.;
}


FloatArrayF< 2 >
ConcreteDPM2::computeDInvDStress1d(double sigma) const
{
    double sign = ( sigma >= 0. ) ? 1. : -1.;
    return { 1. / 3., sign * sqrt(2. / 3.) };
}


double
ConcreteDPM2::computeLateralFlow1d(double sigma, double tempKappa) const
{
    // (dg/dsigma)_yy = dg/dsig / 3 + dg/drho * s_yy / rho with s_yy / rho = -sign(sigma) / sqrt(6)
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    auto dGDInv = computeDGDInv(sig, rho, tempKappa);
    double sign = ( sigma >= 0. ) ? 1. : -1.;
    return dGDInv.at(1) / 3. - sign * dGDInv.at(2) / sqrt(6.);
}


FloatMatrixF< 3, 3 >
ConcreteDPM2::compute1dJacobian(double sigma, double kappa, double deltaLambda) const
{
    double dFDInv = computeDFDInv1d(sigma, kappa);
    double dGDInv = computeDGDInv1d(sigma, kappa);
    double dDGDDInv = computeDDGDDInv1d(sigma, kappa);
    double dKappaDDeltaLambda = computeDKappaDDeltaLambda1d(sigma, kappa);
    double dFDKappa = computeDFDKappa1d(sigma, kappa);
    double dDGDInvDKappa = computeDDGDInvDKappa1d(sigma, kappa);
    double dDKappaDDeltaLambdaDKappa = computeDDKappaDDeltaLambdaDKappa1d(sigma, kappa);
    double dDKappaDDeltaLambdaDInv = computeDDKappaDDeltaLambdaDInv1d(sigma, kappa);

    FloatMatrixF< 3, 3 >answer;
    // unknowns [sigma, kappaP, deltaLambda]
    answer.at(1, 1) = 1. + this->eM * deltaLambda * dDGDDInv;
    answer.at(1, 2) = this->eM * deltaLambda * dDGDInvDKappa;
    answer.at(1, 3) = this->eM * dGDInv;

    answer.at(2, 1) = deltaLambda * dDKappaDDeltaLambdaDInv;
    answer.at(2, 2) = deltaLambda * dDKappaDDeltaLambdaDKappa - 1.;
    answer.at(2, 3) = dKappaDDeltaLambda;

    answer.at(3, 1) = dFDInv;
    answer.at(3, 2) = dFDKappa;
    answer.at(3, 3) = 0.;
    return answer;
}


double
ConcreteDPM2::computeDFDInv1d(double sigma, double tempKappa) const
{
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    return dot(computeDInvDStress1d(sigma), computeDFDInv(sig, rho, theta, tempKappa) );
}


double
ConcreteDPM2::computeDGDInv1d(double sigma, double tempKappa) const
{
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    return dot(computeDInvDStress1d(sigma), computeDGDInv(sig, rho, tempKappa) );
}


double
ConcreteDPM2::computeDDGDDInv1d(double sigma, double tempKappa) const
{
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    auto dInvDStress = computeDInvDStress1d(sigma);
    return dot(dInvDStress, dot(computeDDGDDInv(sig, rho, tempKappa), dInvDStress) );
}


double
ConcreteDPM2::computeDDGDInvDKappa1d(double sigma, double tempKappa) const
{
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    return dot(computeDInvDStress1d(sigma), computeDDGDInvDKappa(sig, rho, tempKappa) );
}


double
ConcreteDPM2::computeDFDKappa1d(double sigma, double tempKappa) const
{
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    return computeDFDKappa(sig, rho, theta, tempKappa);
}


double
ConcreteDPM2::computeDKappaDDeltaLambda1d(double sigma, double tempKappa) const
{
    // Norm of the full plastic strain rate (including the lateral components), as for 3D uniaxial stress
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    return computeDKappaDDeltaLambda(sig, rho, theta, tempKappa);
}


double
ConcreteDPM2::computeDDKappaDDeltaLambdaDKappa1d(double sigma, double tempKappa) const
{
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    return computeDDKappaDDeltaLambdaDKappa(sig, rho, theta, tempKappa);
}


double
ConcreteDPM2::computeDDKappaDDeltaLambdaDInv1d(double sigma, double tempKappa) const
{
    double sig, rho, theta;
    computeTrialCoordinates1d(sigma, sig, rho, theta);
    return dot(computeDInvDStress1d(sigma), computeDDKappaDDeltaLambdaDInv(sig, rho, theta, tempKappa) );
}


double
ConcreteDPM2::computeYieldValue(double sig,
                                double rho,
                                double theta,
                                double tempKappa) const
{
    //compute yieldHard
    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);


    //  compute elliptic function r
    double rFunction = ( 4. * ( 1. - pow(ecc, 2.) ) * pow(cos(theta), 2.) +
                         pow( ( 2. * ecc - 1. ), 2. ) ) /
                       ( 2. * ( 1. - pow(ecc, 2.) ) * cos(theta) +
                         ( 2. * ecc - 1. ) * sqrt(4. * ( 1. - pow(ecc, 2.) ) * pow(cos(theta), 2.)
                                                  + 5. * pow(ecc, 2.) - 4. * ecc) );

    //compute help function Al
    double Al = ( 1. - yieldHardOne ) * pow( ( sig / fc + rho / ( sqrt(6.) * fc ) ), 2. ) +
                sqrt(3. / 2.) * rho / fc;

    //Compute yield equation
    return pow(Al, 2.) +
           pow(yieldHardOne, 2.) * yieldHardTwo * m * ( sig / fc + rho * rFunction / ( sqrt(6.) * fc ) ) -
           pow(yieldHardOne, 2.) * pow(yieldHardTwo, 2.);
}


double
ConcreteDPM2::computeDFDKappa(double sig,
                              double rho,
                              double theta,
                              double tempKappa) const
{
    double dFDKappa;
    //compute yieldHard and yieldSoft
    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);
    // compute the derivative of the hardening and softening laws
    double dYieldHardOneDKappa = computeHardeningOnePrime(tempKappa);
    double dYieldHardTwoDKappa = computeHardeningTwoPrime(tempKappa);
    //compute elliptic function r
    double rFunction =
        ( 4. * ( 1. - pow(ecc, 2) ) * pow(cos(theta), 2) + pow( ( 2. * ecc - 1. ), 2 ) ) /
        ( 2 * ( 1. - pow(ecc, 2) ) * cos(theta) + ( 2. * ecc - 1. ) * sqrt(4. * ( 1. - pow(ecc, 2) ) * pow(cos(theta), 2) + 5. * pow(ecc, 2) - 4. * ecc) );

    //compute help functions Al, Bl
    double Al = ( 1. - yieldHardOne ) * pow( ( sig / fc + rho / ( sqrt(6.) * fc ) ), 2.) + sqrt(3. / 2.) * rho / fc;


    double Bl = sig / fc + rho / ( fc * sqrt(6.) );
    double dFDYieldHardOne = -2. * Al * pow(Bl, 2.)
                             + 2. * yieldHardOne * yieldHardTwo * m * ( sig / fc + rho * rFunction / ( sqrt(6.) * fc ) ) - 2. * yieldHardOne * pow(yieldHardTwo, 2.);

    double dFDYieldHardTwo = pow(yieldHardOne, 2.) * m * ( sig / fc + rho * rFunction / ( sqrt(6.) * fc ) ) - 2. * yieldHardTwo * pow(yieldHardOne, 2.);

    // compute dFDKappa
    dFDKappa = dFDYieldHardOne * dYieldHardOneDKappa +
               dFDYieldHardTwo * dYieldHardTwoDKappa;
    /*
     * set dFDKappa to zero, if it becomes greater than zero.
     * dFDKappa can only be negative or zero in the converged state for
     * the case of hardenig and perfect plasticity. For trial stresses, however,
     * it might be psoitive, which may lead to convergency problems. Therefore,
     * it is set to zero in this cases.
     */
    if ( dFDKappa > 0. ) {
        dFDKappa = 0.;
    }

    return dFDKappa;
}

FloatArrayF< 2 >
ConcreteDPM2::computeDFDInv(double sig,
                            double rho,
                            double theta,
                            double tempKappa) const
{
    //compute yieldHard
    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);

    //compute elliptic function r
    double rFunction = ( 4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta) + ( 2. * ecc - 1. ) * ( 2. * ecc - 1. ) ) /
                       ( 2. * ( 1. - ecc * ecc ) * cos(theta) + ( 2. * ecc - 1. ) * sqrt(4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta)
                                                                                         + 5. * ecc * ecc - 4. * ecc) );

    //compute help functions AL, BL
    double AL = ( 1. - yieldHardOne ) * pow( ( sig / fc + rho / ( sqrt(6.) * fc ) ), 2. ) + sqrt(3. / 2.) * rho / fc;
    double BL = sig / fc + rho / ( fc * sqrt(6.) );

    //compute dfdsig
    double dfdsig = 4. * ( 1. - yieldHardOne ) / fc * AL * BL + yieldHardTwo * pow(yieldHardOne, 2.) * m / fc;

    //compute dfdrho
    double dfdrho = AL / ( sqrt(6.) * fc ) * ( 4. * ( 1. - yieldHardOne ) * BL + 6. ) + rFunction * m * yieldHardTwo * pow(yieldHardOne, 2.) / ( sqrt(6.) * fc );

    return {
        dfdsig, dfdrho
    };
}


double
ConcreteDPM2::computeDKappaDDeltaLambda(double sig,
                                        double rho,
                                        double theta,
                                        double tempKappa) const
{
    auto dGDInv = computeDGDInv(sig, rho, tempKappa);
    double equivalentDGDStress = sqrt(1. / 3. * pow(dGDInv [ 0 ], 2.) + pow(dGDInv [ 1 ], 2.) );
    double ductilityMeasure = computeDuctilityMeasure(sig, rho, theta);
    return equivalentDGDStress / ductilityMeasure; // dKappaDDeltaLambda
}

FloatArrayF< 2 >
ConcreteDPM2::computeDDKappaDDeltaLambdaDInv(double sig,
                                             double rho,
                                             double theta,
                                             double tempKappa) const
{
    //Compute first and second derivative of plastic potential
    auto dGDInv = computeDGDInv(sig, rho, tempKappa);
    auto dDGDDInv = computeDDGDDInv(sig, rho, tempKappa);

    //Compute equivalentDGDStress
    double equivalentDGDStress = sqrt(1. / 3. * pow(dGDInv [ 0 ], 2.) + pow(dGDInv [ 1 ], 2.) );

    //computeDuctilityMeasure
    double ductilityMeasure = computeDuctilityMeasure(sig, rho, theta);

    //Compute dEquivalentDGDStressDInv
    FloatArrayF< 2 >dEquivalentDGDStressDInv;
    dEquivalentDGDStressDInv [ 0 ] =
        ( 2. / 3. * dGDInv [ 0 ] * dDGDDInv(0, 0) + 2. * dGDInv [ 1 ] * dDGDDInv(1, 0) ) / ( 2. * equivalentDGDStress );
    dEquivalentDGDStressDInv [ 1 ] =
        ( 2. / 3. * dGDInv [ 0 ] * dDGDDInv(0, 1) + 2. * dGDInv [ 1 ] * dDGDDInv(1, 1) ) / ( 2. * equivalentDGDStress );


    // compute the derivative of
    auto dDuctilityMeasureDInv = computeDDuctilityMeasureDInv(sig, rho, theta, tempKappa);

    FloatArrayF< 2 >answer;
    answer [ 0 ] = ( dEquivalentDGDStressDInv [ 0 ] * ductilityMeasure - equivalentDGDStress * dDuctilityMeasureDInv [ 0 ] ) / pow(ductilityMeasure, 2.);
    answer [ 1 ] = ( dEquivalentDGDStressDInv [ 1 ] * ductilityMeasure - equivalentDGDStress * dDuctilityMeasureDInv [ 1 ] ) / pow(ductilityMeasure, 2.);
    return answer;
}

FloatArrayF< 6 >
ConcreteDPM2::computeDDKappaDDeltaLambdaDStress(const FloatArrayF< 6 > &stress, double tempKappa) const
{
    auto tmp = computeDeviatoricVolumetricSplit(stress);
    auto deviatoricStress = tmp.first;
    double sig = tmp.second;

    double rho = computeSecondCoordinate(deviatoricStress);
    double theta = computeThirdCoordinate(deviatoricStress);

    auto dDKappaDDeltaLambdaDInv = computeDDKappaDDeltaLambdaDInv(sig, rho, theta, tempKappa);

    // compute dDKappaDDeltaLambdaDCosTheta
    auto dGDInv = computeDGDInv(sig, rho, tempKappa);

    double equivalentDGDStress = sqrt(1. / 3. * pow(dGDInv [ 0 ], 2.) + pow(dGDInv [ 1 ], 2.) );

    double ductilityMeasure = computeDuctilityMeasure(sig, rho, theta);

    //Reuse implementation to compute dKappaDDeltaLambdaDCosTheta
    //Ductility measure has in denominator (2*cos(theta))^2
    double dDKappaDDeltaLambdaDCosTheta = 2. * equivalentDGDStress / ductilityMeasure / cos(theta);

    auto dSigDStress = computeDSigDStress();
    auto dRhoDStress = computeDRhoDStress(stress);
    auto dCosThetaDStress = computeDCosThetaDStress(stress);

    dSigDStress *= dDKappaDDeltaLambdaDInv.at(1);

    dRhoDStress *= dDKappaDDeltaLambdaDInv.at(2);

    dCosThetaDStress *= dDKappaDDeltaLambdaDCosTheta;

    auto dDKappaDDeltaLambdaDStress = dSigDStress + dRhoDStress + dCosThetaDStress;

    return dDKappaDDeltaLambdaDStress;
}

FloatArrayF< 6 >
ConcreteDPM2::computeDDGDStressDKappa(const FloatArrayF< 6 > &stress, double tempKappa) const
{
    FloatArrayF< 6 >answer;

    auto tmp = computeDeviatoricVolumetricSplit(stress);
    auto deviatoricStress = tmp.first;
    double sig = tmp.second;

    double rho = computeSecondCoordinate(deviatoricStress);
    //  double theta = computeThirdCoordinate(deviatoricStress);

    auto dDGDInvDKappa = computeDDGDInvDKappa(sig, rho, tempKappa);
    auto dSigDStress = computeDSigDStress();
    auto dRhoDStress = computeDRhoDStress(stress);

    answer = dSigDStress;
    answer *= dDGDInvDKappa.at(1);

    FloatArrayF< 6 >temp1;
    temp1 = dRhoDStress;
    temp1 *= dDGDInvDKappa.at(2);

    answer += temp1;

    return answer;
}



double
ConcreteDPM2::computeDDKappaDDeltaLambdaDKappa(double sig, double rho, double theta, double tempKappa) const
{
    //Compute first and second derivative of plastic potential
    auto dGDInv = computeDGDInv(sig, rho, tempKappa);
    auto dDGDInvDKappa = computeDDGDInvDKappa(sig, rho, tempKappa);

    double equivalentDGDStress = sqrt( 1. / 3. * pow(dGDInv [ 0 ], 2.) + pow(dGDInv [ 1 ], 2.) );

    double ductilityMeasure = computeDuctilityMeasure(sig, rho, theta);
    //Compute dEquivalentDGDStressDKappa
    double dEquivalentDGDStressDKappa =
        ( 2. / 3. * dGDInv [ 0 ] * dDGDInvDKappa [ 0 ] + 2. * dGDInv [ 1 ] * dDGDInvDKappa [ 1 ] ) / ( 2. * equivalentDGDStress );

    return dEquivalentDGDStressDKappa / ductilityMeasure;
}

FloatArrayF< 2 >
ConcreteDPM2::computeDDuctilityMeasureDInv(double sig,
                                           double rho,
                                           double theta,
                                           double tempKappa) const
{
    double thetaConst = pow(2. * cos(theta), 2.);
    double x = ( -( sig + fc / 3. ) ) / fc;

    if ( x < 0. ) {
        double dXDSig = -1. / fc;
        /* Introduce exponential help function which results in a
         * smooth transition. */
        double EHard = BHard - DHard;
        double FHard = ( BHard - DHard ) * CHard / ( AHard - BHard );

        double dDuctilityMeasureDX = EHard / FHard * exp(x / FHard) / thetaConst;
        return {
            dDuctilityMeasureDX *dXDSig, 0.
        };
    } else {
        double dXDSig = -1. / fc;
        double dDuctilityMeasureDX = -( BHard - AHard ) / ( CHard ) / thetaConst * exp(-x / ( CHard ) );
        return {
            dDuctilityMeasureDX *dXDSig, 0.
        };
    }
}

FloatArrayF< 2 >
ConcreteDPM2::computeDGDInv(double sig,
                            double rho,
                            double tempKappa) const
{
    //compute yieldHard and yieldSoft
    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);

    //Compute dilation parameter
    double AGParam = 3. * this->ft * yieldHardTwo / this->fc + this->m / 2.;
    double BGParam =
        yieldHardTwo * ( 1. + this->ft / this->fc ) / 3. /
        ( log(AGParam) + log(this->dilationConst + 1.) - log(2. * this->dilationConst - 1.) - log(3. * yieldHardTwo + this->m / 2.) );

    double R = ( sig - this->ft * yieldHardTwo / 3. ) / ( this->fc * BGParam );
    double mQ = AGParam * exp(R);

    double Bl = sig / fc + rho / ( fc * sqrt(6.) );

    double Al = ( 1. - yieldHardOne ) * pow(Bl, 2.) + sqrt(3. / 2.) * rho / fc;

    double dgdsig = 4. * ( 1. - yieldHardOne ) / fc * Al * Bl + pow(yieldHardOne, 2.) * mQ / fc;

    double dgdrho = Al / ( sqrt(6.) * fc ) * ( 4. * ( 1. - yieldHardOne ) * Bl + 6. ) +
                    m * pow(yieldHardOne, 2.) / ( sqrt(6.) * fc );

    return {
        dgdsig, dgdrho
    };
}

FloatArrayF< 6 >
ConcreteDPM2::computeDFDStress(const FloatArrayF< 6 > &stress,
                               double tempKappa) const
{
    double sig, rho, theta;
    computeCoordinates(stress, sig, rho, theta);
    auto dFDInv = computeDFDInv(sig, rho, theta, tempKappa);

    double dRDCosTheta = computeDRDCosTheta(theta, this->ecc);

    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);

    //Compute dFDCosTheta. This was not needed for the stress return, but now for the tangent stiffness
    auto dFDCosTheta = dRDCosTheta * pow(yieldHardOne, 2.) * yieldHardTwo * m * rho / ( sqrt(6.) * fc );

    auto dSigDStress = computeDSigDStress();
    auto dRhoDStress = computeDRhoDStress(stress);
    auto dCosThetaDStress = computeDCosThetaDStress(stress);

    dSigDStress *= dFDInv.at(1);
    dRhoDStress *= dFDInv.at(2);
    dCosThetaDStress *= dFDCosTheta;

    auto dFDStress = dSigDStress + dRhoDStress + dCosThetaDStress;

    return dFDStress;
}

FloatArrayF< 6 >
ConcreteDPM2::computeDGDStress(const FloatArrayF< 6 > &stress, const double tempKappa) const
{
    auto tmp = computeDeviatoricVolumetricSplit(stress);
    auto deviatoricStress = tmp.first;
    double sig = tmp.second;
    double rho = computeSecondCoordinate(deviatoricStress);

    //compute dGDSig*dSigDStress + dGDRho*dRhoDStress
    auto dGDInv = computeDGDInv(sig, rho, tempKappa);
    auto dSigDStress = computeDSigDStress();
    auto dRhoDStress = computeDRhoDStress(stress);

    dSigDStress *= dGDInv.at(1);
    dRhoDStress *= dGDInv.at(2);
    dSigDStress += dRhoDStress;

    return dSigDStress;
}



// Full-stress (8x8) Jacobian of the return [6 stress, kappaP, deltaLambda]; used for the consistent tangent
FloatMatrixF< 8, 8 >
ConcreteDPM2::computeFullJacobian(const FloatArrayF< 6 > &stress,
                                  const double deltaLambda,
                                  GaussPoint *gp,
                                  TimeStep *atTime,
                                  const double tempKappa) const
{
    FloatMatrixF< 8, 8 >jacobian;
    auto dFDStress = computeDFDStress(stress, tempKappa);
    auto dGDStress = computeDGDStress(stress, tempKappa);
    auto dDGDDStress = computeDDGDDStress(stress, tempKappa);
    auto dDGDStressDKappa = computeDDGDStressDKappa(stress, tempKappa);
    auto dDKappaDDeltaLambdaDStress = computeDDKappaDDeltaLambdaDStress(stress, tempKappa);

    double sig, rho, theta;
    computeCoordinates(stress, sig, rho, theta);

    double dFDKappa = computeDFDKappa(sig, rho, theta, tempKappa);
    double dKappaDDeltaLambda  = computeDKappaDDeltaLambda(sig, rho, theta, tempKappa);

    double dDKappaDDeltaLambdaDKappa = computeDDKappaDDeltaLambdaDKappa(sig, rho, theta, tempKappa);

    auto d = this->linearElasticMaterial.give3dMaterialStiffnessMatrix(ElasticStiffness, gp, atTime);

    auto helpA = dot(d, dDGDDStress);

    //Assign jacobian
    for ( int i = 0; i < 6; i++ ) {
        for ( int j = 0; j < 6; j++ ) {
            if ( i == j ) {
                jacobian.at(i + 1, j + 1) = 1. + deltaLambda * helpA.at(i + 1, j + 1);
            } else {
                jacobian.at(i + 1, j + 1) = deltaLambda * helpA.at(i + 1, j + 1);
            }
        }
    }

    FloatArrayF< 6 >helpB;
    helpB = dot(d, dDGDStressDKappa);

    for ( int i = 0; i < 6; i++ ) {
        jacobian.at(i + 1, 7) = deltaLambda * helpB.at(i + 1);
    }

    helpB = dot(d, dGDStress);

    for ( int i = 0; i < 6; i++ ) {
        jacobian.at(i + 1, 8) = helpB.at(i + 1);
    }

    for ( int i = 0; i < 6; i++ ) {
        jacobian.at(7, i + 1) = deltaLambda * dDKappaDDeltaLambdaDStress.at(i + 1);
    }


    jacobian.at(7, 7) = deltaLambda * dDKappaDDeltaLambdaDKappa - 1.;
    jacobian.at(7, 8) = dKappaDDeltaLambda;

    for ( int i = 0; i < 6; i++ ) {
        jacobian.at(8, i + 1) = dFDStress.at(i + 1);
    }

    jacobian.at(8, 7) = dFDKappa;
    jacobian.at(8, 8) = 0.;

    return jacobian;
}


FloatMatrixF< 6, 6 >
ConcreteDPM2::computeDDGDDStress(const FloatArrayF< 6 > &stress,
                                 const double tempKappa) const
{
    FloatMatrixF< 6, 6 >answer;

    auto tmp = computeDeviatoricVolumetricSplit(stress);
    auto deviatoricStress = tmp.first;
    double sig = tmp.second;
    double rho = computeSecondCoordinate(deviatoricStress);

    //compute deriviates with respect to invariants
    auto dDGDDInv = computeDDGDDInv(sig, rho, tempKappa);
    auto dGDInv = computeDGDInv(sig, rho, tempKappa);

    //Compute derivatives of invariants with respect to stress
    auto dRhoDStress =  computeDRhoDStress(stress);

    auto dDRhoDDStress = computeDDRhoDDStress(stress);

    auto dSigDStress =  computeDSigDStress();

    //Assemble terms

    //Compute (dDGDDSig*dSigDStress + dDGDSigDRho*dRhoDStress)*dSigDStress
    FloatArrayF< 6 >temp1;
    temp1 = dSigDStress;
    temp1 *= dDGDDInv.at(1, 1);

    FloatArrayF< 6 >temp2;
    temp2 = dRhoDStress;
    temp2 *= dDGDDInv.at(1, 2);

    temp1 += temp2;

    FloatMatrixF< 6, 6 >helpA;
    helpA = dyad(temp1, dSigDStress);

    //Compute (dDGDDRho*dRhoDStress + dDGDRhoDSig*dSigDStress)*dRhoDstress
    temp1 = dRhoDStress;
    temp1 *= dDGDDInv.at(2, 2);

    temp2 = dSigDStress;
    temp2 *= dDGDDInv.at(2, 1);

    temp1 += temp2;

    FloatMatrixF< 6, 6 >helpB;
    helpB = dyad(temp1, dRhoDStress);

    //compute dGDRho * dDRhoDDStress
    FloatMatrixF< 6, 6 >helpC = dDRhoDDStress;
    helpC *= dGDInv.at(2);

    //The term dGDSig*dDSigDDStress is zero

    //sum up all parts
    answer = helpA;
    answer += helpB;
    answer += helpC;

    return answer;
}

FloatArrayF< 2 >
ConcreteDPM2::computeDDGDInvDKappa(double sig,
                                   double rho,
                                   double tempKappa) const
{
    //Compute dilation parameter

    //compute yieldHard and yieldSoft
    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);

    double dYieldHardOneDKappa = computeHardeningOnePrime(tempKappa);
    double dYieldHardTwoDKappa = computeHardeningTwoPrime(tempKappa);

    //Compute dilation parameter
    double AGParam = 3. * this->ft * yieldHardTwo / this->fc + this->m / 2.;
    double BGParamTop = yieldHardTwo * ( 1. + this->ft / this->fc ) / 3.;
    double BGParamBottom = log(AGParam) + log(this->dilationConst + 1.) - log(2. * this->dilationConst - 1.) - log(3. * yieldHardTwo + this->m / 2.);
    double BGParam = BGParamTop / BGParamBottom;

    double R = ( sig - this->ft * yieldHardTwo / 3. ) / ( this->fc * BGParam );
    double mQ = AGParam * exp(R);

    //Compute the derivative of mQ with respect to kappa

    //Derivative of AGParam
    double dAGParamDKappa = 3. * this->ft / this->fc * dYieldHardTwoDKappa;

    //Derivative of BGParam
    double dBGParamTopDKappa = ( 1. + this->ft / this->fc ) / 3. * dYieldHardTwoDKappa;
    double denomLog = 3. * yieldHardTwo + this->m / 2.;
    double dDenomLogDKappa = 3. * dYieldHardTwoDKappa;
    double dBGParamBottomDKappa = dAGParamDKappa / AGParam - dDenomLogDKappa / denomLog;
    double dBGParamDKappa = ( dBGParamTopDKappa * BGParamBottom - BGParamTop * dBGParamBottomDKappa ) / pow(BGParamBottom, 2.);

    //Derivative of R
    double RTop = sig - this->ft * yieldHardTwo / 3.;
    double RBottom = this->fc * BGParam;
    double dRTopDKappa = -this->ft / 3. * dYieldHardTwoDKappa;
    double dRBottomDKappa = this->fc * dBGParamDKappa;
    double dRDKappa = ( dRTopDKappa * RBottom - RTop * dRBottomDKappa ) / pow(RBottom, 2.);

    double dMQDKappa = ( dAGParamDKappa + AGParam * dRDKappa ) * exp(R);

    double Bl = sig / fc + rho / ( fc * sqrt(6.) );

    double Al = ( 1. - yieldHardOne ) * pow(Bl, 2.) + sqrt(3. / 2.) * rho / fc;

    double dAlDYieldHard = -pow(Bl, 2.);

    const double dDGDSigDKappa =
        ( -4. * Al * Bl / fc + 4. * ( 1 - yieldHardOne ) / fc * dAlDYieldHard * Bl ) * dYieldHardOneDKappa +
        dYieldHardOneDKappa * 2 * yieldHardOne * mQ / fc + pow(yieldHardOne, 2.) * dMQDKappa / fc;

    //dDGDSigDKappa = 0.;

    const double dDGDRhoDKappa =
        ( dAlDYieldHard / ( sqrt(6.) * fc ) * ( 4. * ( 1. - yieldHardOne ) * Bl + 6. ) -
          4. * Al / ( sqrt(6.) * fc ) * Bl + m / ( sqrt(6.) * fc ) * 2 * yieldHardOne ) * dYieldHardOneDKappa;

    return {
        dDGDSigDKappa, dDGDRhoDKappa
    };
}

FloatMatrixF< 2, 2 >
ConcreteDPM2::computeDDGDDInv(double sig,
                              double rho,
                              double tempKappa) const
{
    //compute yieldHardOne and yieldSoft
    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);

    //Compute dilation parameter
    double AGParam = 3. * this->ft * yieldHardTwo / this->fc + this->m / 2.;
    double BGParam =
        yieldHardTwo * ( 1. + this->ft / this->fc ) / 3. /
        ( log(AGParam) + log(this->dilationConst + 1.) - log(2. * this->dilationConst - 1.) - log(3. * yieldHardTwo + this->m / 2.) );

    double R = ( sig - this->ft * yieldHardTwo / 3. ) / ( this->fc * BGParam );

    double dMQDSig = AGParam / ( BGParam * fc ) * exp(R);

    //compute help parameter Al and Bl and the corresponding derivatives
    double Bl = sig / fc + rho / ( fc * sqrt(6.) );

    double Al = ( 1. - yieldHardOne ) * pow(Bl, 2.) +
                sqrt(3. / 2.) * rho / fc;

    double dAlDSig = 2. * ( 1. - yieldHardOne ) * Bl / fc;
    double dBlDSig = 1. / fc;

    double dAlDRho = 2. * ( 1. - yieldHardOne ) * Bl / ( fc * sqrt(6.) ) + sqrt(3. / 2.) / fc;
    double dBlDRho = 1. / ( fc * sqrt(6.) );

    //compute second derivatives of g
    double ddgddSig = 4. * ( 1. - yieldHardOne ) / fc * ( dAlDSig * Bl + Al * dBlDSig ) +
                      pow(yieldHardOne, 2.) * dMQDSig / fc;
    // ddgddSig = 0.;

    double ddgddRho = dAlDRho / ( sqrt(6.) * fc ) * ( 4. * ( 1. - yieldHardOne ) * Bl + 6. ) +
                      Al * dBlDRho * 4. * ( 1. - yieldHardOne ) / ( sqrt(6.) * fc );

    double ddgdSigdRho = 4. * ( 1. - yieldHardOne ) / fc * ( dAlDRho * Bl + Al * dBlDRho );
    // ddgdSigdRho = 0.;

    double ddgdRhodSig = dAlDSig / ( sqrt(6.) * fc ) * ( 4. * ( 1. - yieldHardOne ) * Bl + 6. )
                         + Al / ( sqrt(6.) * fc ) * ( 4. * ( 1. - yieldHardOne ) * dBlDSig );
    // ddgdRhodSig = 0.;

    FloatMatrixF< 2, 2 >answer;
    answer.at(1, 1) = ddgddSig;
    answer.at(1, 2) = ddgdSigdRho;
    answer.at(2, 1) = ddgdRhodSig;
    answer.at(2, 2) = ddgddRho;
    return answer;
}



double
ConcreteDPM2::computeAlpha(FloatArrayF< 6 > &effectiveStressTension,
                           FloatArrayF< 6 > &effectiveStressCompression,
                           const FloatArrayF< 6 > &effectiveStress) const
{
    auto tmp = StructuralMaterial::computePrincipalValDir(from_voigt_stress_6(effectiveStress) );
    auto principalStress = tmp.first;
    auto stressPrincipalDir = tmp.second;

    //Split the principal values in a tension and a compression part
    FloatArrayF< 6 >principalStressTension;
    FloatArrayF< 6 >principalStressCompression;

    for ( int i = 1; i <= principalStress.giveSize(); i++ ) {
        if ( principalStress.at(i) >= 0 ) {
            principalStressTension.at(i) = principalStress.at(i);
            principalStressCompression.at(i) = 0.;
        } else {
            principalStressTension.at(i) = 0.;
            principalStressCompression.at(i) = principalStress.at(i);
        }
    }

    //Transform the tension and compression principal stresses back to the original coordinate system

    //Take care of type of stress state for tension
    effectiveStressTension = transformStressVectorTo(stressPrincipalDir, principalStressTension, 1);

    //Take care of type of stress state for compression
    effectiveStressCompression = transformStressVectorTo(stressPrincipalDir, principalStressCompression, 1);

    //Determine the two factors from the stress

    double squareNormOfPrincipalStress = norm_squared(principalStress);

    double alphaTension = 0.;

    if ( squareNormOfPrincipalStress > 0 ) {
        for ( int i = 1; i <= principalStress.giveSize(); i++ ) {
            alphaTension += principalStressTension.at(i) *
                            ( principalStressTension.at(i) + principalStressCompression.at(i) ) / squareNormOfPrincipalStress;
        }
    }

    return 1. - alphaTension;
}


double
ConcreteDPM2::computeHardeningOne(double kappa) const
{
    if ( kappa <= 0. ) {
        return yieldHardInitial;
    } else if ( kappa > 0. && kappa < 1. ) {
        return
            ( 1. - yieldHardInitial - yieldHardPrimePeak ) * pow(kappa, 3.)
            - ( 3. * ( 1. - yieldHardInitial ) - 3. * yieldHardPrimePeak ) * pow(kappa, 2.)
            + ( 3. * ( 1. - yieldHardInitial ) - 2. * yieldHardPrimePeak ) * kappa
            + yieldHardInitial;
    } else {
        return 1.;
    }
}


double
ConcreteDPM2::computeHardeningOnePrime(double kappa) const
{
    if ( kappa <= 0. ) {
        return 3. * ( 1 - yieldHardInitial ) - 2. * yieldHardPrimePeak;
    } else if ( kappa >= 0. && kappa < 1. ) {
        return
            3. * ( 1. - yieldHardInitial - yieldHardPrimePeak ) * pow(kappa, 2.)
            - 2. * ( 3. * ( 1. - yieldHardInitial ) - 3. * yieldHardPrimePeak ) * kappa
            + ( 3. * ( 1. - yieldHardInitial ) - 2. * yieldHardPrimePeak );
    } else {
        return 0.;
    }
}


double
ConcreteDPM2::computeHardeningTwo(double kappa) const
{
    if ( kappa <= 0. ) {
        return 1.;
    } else if ( kappa > 0. && kappa < 1. ) {
        return 1.;
    } else {
        return 1. + ( kappa - 1. ) * yieldHardPrimePeak;
    }
}


double
ConcreteDPM2::computeHardeningTwoPrime(double kappa) const
{
    if ( kappa <= 0. ) {
        return 0.;
    } else if ( kappa >= 0. && kappa < 1. ) {
        return 0.;
    } else {
        return yieldHardPrimePeak;
    }
}

FloatMatrixF< 6, 6 >
ConcreteDPM2::give3dMaterialStiffnessMatrix(MatResponseMode mode,
                                            GaussPoint *gp,
                                            TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );
    if ( mode == SecantStiffness ) {
        return this->compute3dSecantStiffness(gp, tStep);
    } else if ( mode == TangentStiffness ) {
        const int stateFlag = status->giveTempStateFlag();
        if ( stateFlag == ConcreteDPM2Status::ConcreteDPM2_PlasticDamage || stateFlag == ConcreteDPM2Status::ConcreteDPM2_Plastic ) {
            if ( this->numTangent ) {
                return this->compute3dNumericalTangent(gp, tStep);
            }
            // The return ended elastically if the plastic multiplier is zero.
            if ( status->giveDeltaLambda() > 0. ) {
                return this->compute3dTangentStiffness(gp, tStep);
            }
            return this->compute3dSecantStiffness(gp, tStep);
        } else {
            return this->compute3dSecantStiffness(gp, tStep);
        }
    }
    //Elastic case
    return this->linearElasticMaterial.give3dMaterialStiffnessMatrix(mode, gp, tStep);
}


FloatMatrixF< 6, 6 >
ConcreteDPM2::compute3dSecantStiffness(GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );

    //  Damage parameters
    double omegaTension = min(status->giveTempDamageTension(), 0.999999);
    double omegaCompression = min(status->giveTempDamageCompression(), 0.999999);

    double alpha = status->giveTempAlpha();

    auto d = this->linearElasticMaterial.give3dMaterialStiffnessMatrix(ElasticStiffness, gp, tStep);

    // Damage-scaled elastic secant for scalar (damflag 2) and isotropic (damflag 3) damage.
    // damflag 1 (split) keeps the elastic stiffness (a scalar factor cannot represent the split).
    if ( damageFlag == 2 ) {
        d *= ( 1. - ( 1. - alpha ) * omegaTension ) * ( 1. - alpha * omegaCompression );
    } else if ( damageFlag == 3 ) {
        d *= ( 1. - omegaTension );
    }

    return d;
}

FloatMatrixF< 6, 6 >
ConcreteDPM2::compute3dTangentStiffness(GaussPoint *gp, TimeStep *tStep) const
{
    FloatMatrixF< 6, 6 >answer;

    FloatArrayF< 6 >effectiveStress;
    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );
    // Tangent of the return for the stress divided by the rate factor (see performPlasticityReturn),
    // which equals the tangent of the unscaled problem.
    effectiveStress = status->giveTempEffectiveStress() / giveCurrentRateFactor(gp);

    double tempKappa = status->giveTempKappaP();
    double deltaLambda = status->giveDeltaLambda();

    //Consistent tangent of the effective-stress return; damage scaling is applied below
    auto d = this->linearElasticMaterial.give3dMaterialStiffnessMatrix(ElasticStiffness, gp, tStep);

    FloatMatrixF< 8, 8 >fullJacobian = computeFullJacobian(effectiveStress, deltaLambda, gp, tStep, tempKappa);

    FloatMatrixF< 8, 8 >invFullJacobian = inv(fullJacobian);

    FloatMatrixF< 6, 6 >help;
    for ( int i = 1; i <= 6; i++ ) {
        for ( int j = 1; j <= 6; j++ ) {
            help.at(i, j) = invFullJacobian.at(i, j);
        }
    }

    answer = dot(help, d);

    //  Damage parameters
    double omegaTension = min(status->giveTempDamageTension(), 0.999999);
    double omegaCompression = min(status->giveTempDamageCompression(), 0.999999);
    double alpha = status->giveTempAlpha();

    // Damage scaling: damflag 1 (split) keeps the undamaged Dep; damflag 2/3 (scalar/isotropic)
    // apply the consistent (1-omega) factor.
    if ( damageFlag == 2 ) {
        answer *= ( 1. - ( 1. - alpha ) * omegaTension ) * ( 1. - alpha * omegaCompression );
    } else if ( damageFlag == 3 ) {
        answer *= ( 1. - omegaTension );
    }

    if ( this->symTangent ) {
        FloatMatrixF< 6, 6 >sym;
        for ( int i = 1; i <= 6; i++ ) {
            for ( int j = 1; j <= 6; j++ ) {
                sym.at(i, j) = 0.5 * ( answer.at(i, j) + answer.at(j, i) );
            }
        }
        answer = sym;
    }

    return answer;
}


FloatMatrixF< 6, 6 >
ConcreteDPM2::compute3dNumericalTangent(GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );
    FloatArray s6 = status->giveTempStrainVector();
    FloatArrayF< 6 >strain;
    for ( int i = 1; i <= 6; i++ ) {
        strain.at(i) = s6.at(i);
    }
    double dl = this->numTangentPert * this->e0;

    // All evaluations start at the subdivision depth of the residual evaluation, so that the last one
    // restores its state.
    const int startDepth = status->giveStartDepth();

    FloatMatrixF< 6, 6 >answer;
    for ( int j = 1; j <= 6; j++ ) {
        auto sp = strain; sp.at(j) += dl;
        auto sm = strain; sm.at(j) -= dl;
        status->setSubdivisionDepth(startDepth);
        auto fp = this->giveRealStressVector_3d(sp, gp, tStep);
        status->setSubdivisionDepth(startDepth);
        auto fm = this->giveRealStressVector_3d(sm, gp, tStep);
        for ( int i = 1; i <= 6; i++ ) {
            answer.at(i, j) = ( fp.at(i) - fm.at(i) ) / ( 2. * dl );
        }
    }
    status->setSubdivisionDepth(startDepth);
    this->giveRealStressVector_3d(strain, gp, tStep); // restore temp state

    if ( this->symTangent ) {
        FloatMatrixF< 6, 6 >sym;
        for ( int i = 1; i <= 6; i++ ) {
            for ( int j = 1; j <= 6; j++ ) {
                sym.at(i, j) = 0.5 * ( answer.at(i, j) + answer.at(j, i) );
            }
        }
        answer = sym;
    }

    return answer;
}


FloatMatrixF< 1, 1 >
ConcreteDPM2::compute1dNumericalTangent(GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );
    double strain = status->giveTempStrainVector().at(1);
    double dl = this->numTangentPert * this->e0;

    // All evaluations start at the subdivision depth of the residual evaluation, so that the last one
    // restores its state.
    const int startDepth = status->giveStartDepth();

    status->setSubdivisionDepth(startDepth);
    auto fp = this->giveRealStressVector_1d(FloatArrayF< 1 >{ strain + dl }, gp, tStep);
    status->setSubdivisionDepth(startDepth);
    auto fm = this->giveRealStressVector_1d(FloatArrayF< 1 >{ strain - dl }, gp, tStep);
    status->setSubdivisionDepth(startDepth);
    this->giveRealStressVector_1d(FloatArrayF< 1 >{ strain }, gp, tStep); // restore

    return FloatMatrixF< 1, 1 >{ ( fp.at(1) - fm.at(1) ) / ( 2. * dl ) };
}


void
ConcreteDPM2::computeCoordinates(const FloatArrayF< 6 > &stress, double &sigNew, double &rhoNew, double &thetaNew) const
{
    auto tmp = computeDeviatoricVolumetricSplit(stress);
    auto deviatoricStress = tmp.first;
    sigNew = tmp.second;
    rhoNew = computeSecondCoordinate(deviatoricStress);
    thetaNew = computeThirdCoordinate(deviatoricStress);
}

void
ConcreteDPM2::assignStateFlag(GaussPoint *gp) const
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    //Get kappaD from status to define state later on
    double damageTension = status->giveDamageTension();
    double damageCompression = status->giveDamageCompression();
    double tempDamageTension = status->giveTempDamageTension();
    double tempDamageCompression = status->giveTempDamageCompression();
    double kappaP = status->giveKappaP();
    double tempKappaP = status->giveTempKappaP();

    if ( tempKappaP > kappaP ) {
        const int tempFlag = status->giveTempStateFlag();
        bool atVertex = ( tempFlag == ConcreteDPM2Status::ConcreteDPM2_VertexTension ||
                          tempFlag == ConcreteDPM2Status::ConcreteDPM2_VertexCompression );
        if ( tempDamageTension > damageTension ||  tempDamageTension == 1. ||
             tempDamageCompression > damageCompression || tempDamageCompression == 1. ) {
            if ( tempFlag == ConcreteDPM2Status::ConcreteDPM2_VertexTension ) {
                status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_VertexTensionDamage);
            } else if ( tempFlag == ConcreteDPM2Status::ConcreteDPM2_VertexCompression )      {
                status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_VertexCompressionDamage);
            } else   {
                status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_PlasticDamage);
            }
        } else if ( !atVertex ) {
            // keep a vertex flag so the stiffness dispatch uses the secant (tangent singular at apex)
            status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_Plastic);
        }
    } else {
        const int state_flag = status->giveStateFlag();
        if ( tempDamageTension > damageTension || tempDamageTension == 1. ||
             tempDamageCompression > damageCompression || tempDamageCompression == 1. ) {
            status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_Damage);
        } else {
            if ( state_flag == ConcreteDPM2Status::ConcreteDPM2_Elastic ) {
                status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_Elastic);
            } else {
                status->letTempStateFlagBe(ConcreteDPM2Status::ConcreteDPM2_Unloading);
            }
        }
    }
}


double
ConcreteDPM2::computeDRDCosTheta(const double theta, const double ecc) const
{
    //    double thetaCrit = M_PI/3.*0.999;
    double ACostheta = 4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta) +
                       ( 2. * ecc - 1. ) * ( 2. * ecc - 1. );
    double BCostheta = 2. * ( 1. - ecc * ecc ) * cos(theta) +
                       ( 2. * ecc - 1. ) * sqrt(4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta)
                                                + 5. * ecc * ecc - 4. * ecc);
    double A1Costheta = 8. * ( 1. - pow(ecc, 2.) ) * cos(theta);
    double B1Costheta = 2. * ( 1. - pow(ecc, 2.) ) +
                        4. * ( 2. * ecc - 1. ) * ( 1. - pow(ecc, 2.) ) * cos(theta) /
                        sqrt(4. * ( 1. - pow(ecc, 2.) ) * pow(cos(theta), 2.) +
                             5. * pow(ecc, 2.) - 4. * ecc);
    double dRDCostheta = A1Costheta / BCostheta - ACostheta / pow(BCostheta, 2.) * B1Costheta;
    return dRDCostheta;
}

double
ConcreteDPM2::computeDDRDDCosTheta(const double theta, const double ecc) const
{
    //  double thetaCrit = M_PI/3.*0.999;
    // if (thetaCrit<theta){
    //  printf("theta = %e\n", theta);
    //  return 0;
    // }

    //compute the derivative of the  rFunction with respect to costheta
    double atheta = 4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta) +
                    ( 2. * ecc - 1. ) * ( 2. * ecc - 1. );
    double btheta = 2. * ( 1. - ecc * ecc ) * cos(theta) +
                    ( 2. * ecc - 1. ) * sqrt(4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta)
                                             + 5. * ecc * ecc - 4. * ecc);
    double a1theta = 8. * ( 1. - ecc * ecc ) * cos(theta);
    double b1theta = 2. * ( 1. - ecc * ecc ) +
                     4. * ( 2. * ecc - 1. ) * ( 1. - ecc * ecc ) * cos(theta) /
                     sqrt(4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta) +
                          5. * ecc * ecc - 4. * ecc);

    //compute the second derivative of rFunction with respect to theta
    double a2theta = 8. * ( 1. - pow(ecc, 2.) );
    double Ntheta = 4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta) +
                    5. * ecc * ecc - 4. * ecc;
    printf( "cos(theta) = %e\n", cos(theta) );
    double b2theta =  4. * ( 2. * ecc - 1. ) * ( 1. - ecc * ecc ) / sqrt(Ntheta) *
                     ( 1. - 4. * ( 1. - ecc * ecc ) * cos(theta) * cos(theta) / Ntheta );
    double ddrddcostheta = a2theta / btheta - 2. * a1theta * b1theta / ( btheta * btheta ) -
                           atheta * b2theta / ( btheta * btheta ) +
                           2. * atheta * b1theta * b1theta / ( btheta * btheta * btheta );

    return ddrddcostheta;
}


FloatArrayF< 6 >
ConcreteDPM2::computeDCosThetaDStress(const FloatArrayF< 6 > &stress) const
{
    //compute volumetric deviatoric split
    auto deviatoricStress = computeDeviator(stress);

    //compute the coordinates
    double rho = computeSecondCoordinate(deviatoricStress);

    //compute principal stresses and directions
    //auto [principalDeviatoricStress, principalDir] = computePrincipalValDir(from_voigt_stress(deviatoricStress)); // c++17
    auto tmp = computePrincipalValDir(from_voigt_stress_6(deviatoricStress) );
    auto principalDeviatoricStress = tmp.first;
    auto principalDir = tmp.second;

    //compute the derivative of s1 with respect to the cartesian stress
    FloatArrayF< 6 >ds1DStress;
    ds1DStress.at(1) = principalDir.at(1, 1) * principalDir.at(1, 1) - 1. / 3.;
    ds1DStress.at(2) = principalDir.at(2, 1) * principalDir.at(2, 1) - 1. / 3.;
    ds1DStress.at(3) = principalDir.at(3, 1) * principalDir.at(3, 1) - 1. / 3.;
    ds1DStress.at(4) = 2. * principalDir.at(2, 1) * principalDir.at(3, 1);
    ds1DStress.at(5) = 2. * principalDir.at(3, 1) * principalDir.at(1, 1);
    ds1DStress.at(6) = 2. * principalDir.at(1, 1) * principalDir.at(2, 1);

    //compute dCosThetaDStress
    auto dCosThetaDStress = ds1DStress * ( sqrt(3. / 2.) * rho / pow(rho, 2.) ) +
                            computeDRhoDStress(stress) * ( -sqrt(3. / 2.) * principalDeviatoricStress [ 0 ] / pow(rho, 2.) );
    return dCosThetaDStress;
}


FloatMatrixF< 6, 6 >
ConcreteDPM2::computeDDCosThetaDDStress(const FloatArrayF< 6 > &stress) const
{
    //compute volumetric deviatoric split
    auto deviatoricStress = computeDeviator(stress);

    //compute the coordinate
    double rho = computeSecondCoordinate(deviatoricStress);

    //compute principal stresses and directions
    //auto [principalDeviatoricStress, principalDir] = computePrincipalValDir(from_voigt_stress(deviatoricStress)); // c++17
    auto tmp = computePrincipalValDir(from_voigt_stress_6(deviatoricStress) );
    auto principalDeviatoricStress = tmp.first;
    auto principalDir = tmp.second;


    //compute the derivative of s1 with respect to the cartesian stress
    FloatArrayF< 6 >dS1DStress;
    dS1DStress.at(1) = principalDir.at(1, 1) * principalDir.at(1, 1) - 1. / 3.;
    dS1DStress.at(2) = principalDir.at(2, 1) * principalDir.at(2, 1) - 1. / 3.;
    dS1DStress.at(3) = principalDir.at(3, 1) * principalDir.at(3, 1) - 1. / 3.;
    dS1DStress.at(4) = 2. * principalDir.at(2, 1) * principalDir.at(3, 1);
    dS1DStress.at(5) = 2. * principalDir.at(3, 1) * principalDir.at(1, 1);
    dS1DStress.at(6) = 2. * principalDir.at(1, 1) * principalDir.at(2, 1);

    //compute the second derivative of costheta
    FloatMatrixF< 6, 6 >dDCosThetaDDStress;
    //compute the product of dS1DStress and DRhoDStress
    auto dRhoDStress = computeDRhoDStress(stress);
    FloatMatrixF< 6, 6 >dS1DRho;
    for ( int v = 0; v < 6; v++ ) {
        for ( int w = 0; w < 6; w++ ) {
            dS1DRho.at(v + 1, w + 1) = dS1DStress.at(v + 1) * dRhoDStress.at(w + 1);
        }
    }

    //compute the square of dRhoDStress and DRhoDStress
    FloatMatrixF< 6, 6 >dRhoDRho;
    for ( int v = 0; v < 6; v++ ) {
        for ( int w = 0; w < 6; w++ ) {
            dRhoDRho.at(v + 1, w + 1) = dRhoDStress.at(v + 1) * dRhoDStress.at(w + 1);
        }
    }

    //compute the product of dRhoDStress and DS1DStress
    FloatMatrixF< 6, 6 >dRhoDS1;
    for ( int v = 0; v < 6; v++ ) {
        for ( int w = 0; w < 6; w++ ) {
            dRhoDS1.at(v + 1, w + 1) = dRhoDStress.at(v + 1) * dS1DStress.at(w + 1);
        }
    }

    auto dDRhoDDStress = computeDDRhoDDStress(stress);
    dDCosThetaDDStress = dDRhoDDStress;
    dDCosThetaDDStress *= ( -sqrt(3. / 2.) * principalDeviatoricStress.at(1) / pow(rho, 2.) );

    auto helpB1 = dS1DRho;
    helpB1 *= ( -sqrt(3. / 2.) / pow(rho, 2.) );

    auto helpC1 = dRhoDRho;
    helpC1 *= ( sqrt(6.) * principalDeviatoricStress.at(1) / pow(rho, 3.) );

    auto helpD1 = dRhoDS1;
    helpD1 *= ( -sqrt(3. / 2.) / pow(rho, 2.) );
    dDCosThetaDDStress += helpB1;
    dDCosThetaDDStress += helpC1;
    dDCosThetaDDStress += helpD1;

    return dDCosThetaDDStress;
}


FloatArrayF< 6 >
ConcreteDPM2::computeDRhoDStress(const FloatArrayF< 6 > &stress) const
{
    //compute volumetric deviatoric split
    auto deviatoricStress = computeDeviator(stress);
    double rho = computeSecondCoordinate(deviatoricStress);

    //compute the derivative of J2 with respect to the stress
    auto dJ2DStress = deviatoricStress;
    for ( int i = 3; i < 6; i++ ) {
        dJ2DStress.at(i + 1) = deviatoricStress.at(i + 1) * 2.0;
    }

    //compute the derivative of rho with respect to stress
    return dJ2DStress * ( 1. / rho );
}

FloatArrayF< 6 >
ConcreteDPM2::computeDSigDStress() const
{
    return {
        1. / 3., 1. / 3., 1. / 3., 0., 0., 0.
    };
}


FloatMatrixF< 6, 6 >
ConcreteDPM2::computeDDRhoDDStress(const FloatArrayF< 6 > &stress) const
{
    //compute volumetric deviatoric split
    auto deviatoricStress = computeDeviator(stress);
    double rho = computeSecondCoordinate(deviatoricStress);

    //compute first dericative of J2
    auto dJ2dstress = deviatoricStress;
    for ( int i = 3; i < 6; i++ ) {
        dJ2dstress.at(i + 1) = deviatoricStress.at(i + 1) * 2.;
    }

    //compute second derivative of J2
    FloatMatrixF< 6, 6 >ddJ2ddstress;
    for ( int i = 0; i < 6; i++ ) {
        if ( i < 3 ) {
            ddJ2ddstress.at(i + 1, i + 1) = 2. / 3.;
        }

        if ( i > 2 ) {
            ddJ2ddstress.at(i + 1, i + 1) = 2.;
        }
    }

    ddJ2ddstress.at(1, 2) = -1. / 3.;
    ddJ2ddstress.at(1, 3) = -1. / 3.;
    ddJ2ddstress.at(2, 1) = -1. / 3.;
    ddJ2ddstress.at(2, 3) = -1. / 3.;
    ddJ2ddstress.at(3, 1) = -1. / 3.;
    ddJ2ddstress.at(3, 2) = -1. / 3.;

    return ddJ2ddstress * ( 1. / rho ) + dyad(dJ2dstress, dJ2dstress) * ( -1. / ( rho * rho * rho ) );
}

//   ***********************************************
//   *** PLANE STRESS STRESS RETURN (ConcreteDPM2) ***
//   ***********************************************
//
// See the hand-off note / algoCDPM.tex, section "Suggested algorithm for plane
// stress conditions". The return works with the in-plane principal effective
// stresses (s1, s2), with kappa and deltaLambda as the other two unknowns of a
// 4x4 Newton system. Everything is stored back in the existing 6-component
// status fields (sigma_z = 0, epsPz kept in component zz of plasticStrain), so
// the damage part of the model (computeDamage, checkForUnAndReloading, ...) is
// reused completely unchanged.

namespace {
// Dedicated sign function with sgn(0) = 0 (average of the one-sided derivatives).
// Needed for the Lode angle derivatives below: using std::copysign-like +-1 at
// zero was found (see hand-off note) to not converge for an equibiaxial trial state.
double
sgn_PlaneStress(double x, double tol)
{
    if ( x > tol ) {
        return 1.;
    } else if ( x < -tol ) {
        return -1.;
    } else {
        return 0.;
    }
}
}

ConcreteDPM2::PlaneStressInvariants
ConcreteDPM2::computeInvariants_PlaneStress(double s1, double s2) const
{
    PlaneStressInvariants inv;
    inv.s1 = s1;
    inv.s2 = s2;
    inv.sig = ( s1 + s2 ) / 3.;
    inv.rho = sqrt(2. / 3. * ( s1 * s1 + s2 * s2 - s1 * s2 ) );

    double denomTheta = s1 * s1 - s1 * s2 + s2 * s2;
    double cos3theta = 0.;
    if ( denomTheta > 0. ) {
        cos3theta = ( 2. * pow(s1, 3.) - 3. * s1 * s1 * s2 - 3. * s1 * s2 * s2 + 2. * pow(s2, 3.) ) /
                    ( 2. * pow(denomTheta, 1.5) );
    }
    cos3theta = max(-1., min(1., cos3theta) );
    inv.theta = acos(cos3theta) / 3.;

    if ( inv.rho > 0. ) {
        double tol = CDPM2_TOL * inv.rho;

        inv.dRho[0] = ( 2. * s1 - s2 ) / ( 3. * inv.rho );
        inv.dRho[1] = ( 2. * s2 - s1 ) / ( 3. * inv.rho );

        double rho3 = pow(inv.rho, 3.);
        inv.ddRho.at(1, 1) = 2. / ( 3. * inv.rho ) - pow(2. * s1 - s2, 2.) / ( 9. * rho3 );
        inv.ddRho.at(1, 2) = -1. / ( 3. * inv.rho ) - ( 2. * s1 - s2 ) * ( 2. * s2 - s1 ) / ( 9. * rho3 );
        inv.ddRho.at(2, 1) = inv.ddRho.at(1, 2);
        inv.ddRho.at(2, 2) = 2. / ( 3. * inv.rho ) - pow(2. * s2 - s1, 2.) / ( 9. * rho3 );

        double sgnS1 = sgn_PlaneStress(s1, tol);
        double sgnS2 = sgn_PlaneStress(s2, tol);
        double sgnS1MinusS2 = sgn_PlaneStress(s1 - s2, tol);
        double sgnS2MinusS1 = sgn_PlaneStress(s2 - s1, tol);

        inv.dTheta[0] = -sqrt(3.) / 2. * sgnS1 * sgnS1MinusS2 * fabs(s2) / denomTheta;
        inv.dTheta[1] = -sqrt(3.) / 2. * sgnS2 * sgnS2MinusS1 * fabs(s1) / denomTheta;
    }

    return inv;
}


double
ConcreteDPM2::computeDFDTheta(double sig, double rho, double theta, double kappa) const
{
    double yieldHardOne = computeHardeningOne(kappa);
    double yieldHardTwo = computeHardeningTwo(kappa);

    double dRDCosTheta = computeDRDCosTheta(theta, this->ecc);
    double rPrime = -sin(theta) * dRDCosTheta;

    return this->m * pow(yieldHardOne, 2.) * yieldHardTwo * rho * rPrime / ( sqrt(6.) * fc );
}


double
ConcreteDPM2::computeDFDKappa_NoCutoff(double sig, double rho, double theta, double tempKappa) const
{
    // Same formula as computeDFDKappa, but without clipping positive values to
    // zero (the document this is based on has no such cut-off).
    double yieldHardOne = computeHardeningOne(tempKappa);
    double yieldHardTwo = computeHardeningTwo(tempKappa);
    double dYieldHardOneDKappa = computeHardeningOnePrime(tempKappa);
    double dYieldHardTwoDKappa = computeHardeningTwoPrime(tempKappa);

    double rFunction =
        ( 4. * ( 1. - pow(ecc, 2) ) * pow(cos(theta), 2) + pow( ( 2. * ecc - 1. ), 2 ) ) /
        ( 2 * ( 1. - pow(ecc, 2) ) * cos(theta) + ( 2. * ecc - 1. ) * sqrt(4. * ( 1. - pow(ecc, 2) ) * pow(cos(theta), 2) + 5. * pow(ecc, 2) - 4. * ecc) );

    double Al = ( 1. - yieldHardOne ) * pow( ( sig / fc + rho / ( sqrt(6.) * fc ) ), 2.) + sqrt(3. / 2.) * rho / fc;
    double Bl = sig / fc + rho / ( fc * sqrt(6.) );

    double dFDYieldHardOne = -2. * Al * pow(Bl, 2.)
                             + 2. * yieldHardOne * yieldHardTwo * m * ( sig / fc + rho * rFunction / ( sqrt(6.) * fc ) ) - 2. * yieldHardOne * pow(yieldHardTwo, 2.);

    double dFDYieldHardTwo = pow(yieldHardOne, 2.) * m * ( sig / fc + rho * rFunction / ( sqrt(6.) * fc ) ) - 2. * yieldHardTwo * pow(yieldHardOne, 2.);

    return dFDYieldHardOne * dYieldHardOneDKappa + dFDYieldHardTwo * dYieldHardTwoDKappa;
}


double
ConcreteDPM2::computeDKDTheta(double sig, double rho, double theta, double kappa) const
{
    // k = h(sig,theta)*Gamma(sig,rho,kappa), h = (2 cos theta)^2 / x_h(sig)
    // dh/dtheta = -8 cos theta sin theta / x_h = -2 h tan theta  =>  dk/dtheta = -2 k tan theta
    double k = computeDKappaDDeltaLambda(sig, rho, theta, kappa);
    return -2. * k * tan(theta);
}


FloatArrayF< 2 >
ConcreteDPM2::computeDFDPrincipal_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    auto dFDInv = computeDFDInv(inv.sig, inv.rho, inv.theta, kappa);
    double dFDTheta = computeDFDTheta(inv.sig, inv.rho, inv.theta, kappa);

    FloatArrayF< 2 >answer;
    answer[0] = dFDInv.at(1) / 3. + inv.dRho[0] * dFDInv.at(2) + inv.dTheta[0] * dFDTheta;
    answer[1] = dFDInv.at(1) / 3. + inv.dRho[1] * dFDInv.at(2) + inv.dTheta[1] * dFDTheta;
    return answer;
}


FloatArrayF< 2 >
ConcreteDPM2::computeDGDPrincipal_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    auto dGDInv = computeDGDInv(inv.sig, inv.rho, kappa);

    FloatArrayF< 2 >answer;
    answer[0] = dGDInv.at(1) / 3. + inv.dRho[0] * dGDInv.at(2);
    answer[1] = dGDInv.at(1) / 3. + inv.dRho[1] * dGDInv.at(2);
    return answer;
}


FloatMatrixF< 2, 2 >
ConcreteDPM2::computeDDGDDPrincipal_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    auto dDGDDInv = computeDDGDDInv(inv.sig, inv.rho, kappa);
    auto dGDInv = computeDGDInv(inv.sig, inv.rho, kappa);

    double gVV = dDGDDInv.at(1, 1);
    double gVRho = dDGDDInv.at(1, 2);
    double gRhoRho = dDGDDInv.at(2, 2);
    double gRho = dGDInv.at(2);

    FloatMatrixF< 2, 2 >answer;
    for ( int i = 0; i < 2; i++ ) {
        for ( int j = 0; j < 2; j++ ) {
            answer.at(i + 1, j + 1) = gVV / 9. +
                                      ( inv.dRho[i] + inv.dRho[j] ) / 3. * gVRho +
                                      inv.dRho[i] * inv.dRho[j] * gRhoRho +
                                      inv.ddRho.at(i + 1, j + 1) * gRho;
        }
    }
    return answer;
}


FloatArrayF< 2 >
ConcreteDPM2::computeDDGDPrincipalDKappa_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    auto dDGDInvDKappa = computeDDGDInvDKappa(inv.sig, inv.rho, kappa);

    FloatArrayF< 2 >answer;
    answer[0] = dDGDInvDKappa.at(1) / 3. + inv.dRho[0] * dDGDInvDKappa.at(2);
    answer[1] = dDGDInvDKappa.at(1) / 3. + inv.dRho[1] * dDGDInvDKappa.at(2);
    return answer;
}


FloatArrayF< 2 >
ConcreteDPM2::computeDKDPrincipal_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    auto dKDInv = computeDDKappaDDeltaLambdaDInv(inv.sig, inv.rho, inv.theta, kappa);
    double dKDTheta = computeDKDTheta(inv.sig, inv.rho, inv.theta, kappa);

    FloatArrayF< 2 >answer;
    answer[0] = dKDInv.at(1) / 3. + inv.dRho[0] * dKDInv.at(2) + inv.dTheta[0] * dKDTheta;
    answer[1] = dKDInv.at(1) / 3. + inv.dRho[1] * dKDInv.at(2) + inv.dTheta[1] * dKDTheta;
    return answer;
}


double
ConcreteDPM2::computeDGDSigmaZ_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    // Needed only for the out-of-plane plastic strain increment. Must be derived
    // from the full 3D invariants (differentiate w.r.t. sigma_3, then set sigma_3 = 0),
    // not from the sigma_3 = 0 reduced forms of rho/theta used elsewhere here.
    auto dGDInv = computeDGDInv(inv.sig, inv.rho, kappa);
    if ( inv.rho <= 0. ) {
        return dGDInv.at(1) / 3.;
    }
    return dGDInv.at(1) / 3. - ( inv.s1 + inv.s2 ) / ( 3. * inv.rho ) * dGDInv.at(2);
}


FloatMatrixF< 4, 4 >
ConcreteDPM2::computeJacobian_PlaneStress(const PlaneStressInvariants &inv, double kappa, double deltaLambda) const
{
    auto g = computeDGDPrincipal_PlaneStress(inv, kappa);
    auto G = computeDDGDDPrincipal_PlaneStress(inv, kappa);
    auto Gk = computeDDGDPrincipalDKappa_PlaneStress(inv, kappa);
    auto f = computeDFDPrincipal_PlaneStress(inv, kappa);
    // psreturn 0 and 1 clip a positive dF/dKappa to zero (the pre-existing 3d
    // convention); 2 and 3 use the uncut formula of the hand-off note.
    const bool clipDFDKappa = ( this->psReturnFlag == 0 ) ||
                              ( this->psReturnFlag == 1 );
    double fKappa = clipDFDKappa ?
                    computeDFDKappa(inv.sig, inv.rho, inv.theta, kappa) :
                    computeDFDKappa_NoCutoff(inv.sig, inv.rho, inv.theta, kappa);
    double k = computeDKappaDDeltaLambda(inv.sig, inv.rho, inv.theta, kappa);
    auto kPrincipal = computeDKDPrincipal_PlaneStress(inv, kappa);
    double kKappa = computeDDKappaDDeltaLambdaDKappa(inv.sig, inv.rho, inv.theta, kappa);

    double Estar = this->eM / ( 1. - this->nu * this->nu );

    FloatMatrixF< 4, 4 >J;
    J.at(1, 1) = 1. + deltaLambda * Estar * ( G.at(1, 1) + this->nu * G.at(2, 1) );
    J.at(1, 2) = deltaLambda * Estar * ( G.at(1, 2) + this->nu * G.at(2, 2) );
    J.at(1, 3) = deltaLambda * Estar * ( Gk[0] + this->nu * Gk[1] );
    J.at(1, 4) = Estar * ( g[0] + this->nu * g[1] );

    J.at(2, 1) = deltaLambda * Estar * ( this->nu * G.at(1, 1) + G.at(2, 1) );
    J.at(2, 2) = 1. + deltaLambda * Estar * ( this->nu * G.at(1, 2) + G.at(2, 2) );
    J.at(2, 3) = deltaLambda * Estar * ( this->nu * Gk[0] + Gk[1] );
    J.at(2, 4) = Estar * ( this->nu * g[0] + g[1] );

    J.at(3, 1) = -deltaLambda * kPrincipal[0];
    J.at(3, 2) = -deltaLambda * kPrincipal[1];
    J.at(3, 3) = 1. - deltaLambda * kKappa;
    J.at(3, 4) = -k;

    J.at(4, 1) = f[0];
    J.at(4, 2) = f[1];
    J.at(4, 3) = fKappa;
    J.at(4, 4) = 0.;

    return J;
}


ConcreteDPM2::PlaneStressLinearization
ConcreteDPM2::computeLinearization_PlaneStress(const FloatArrayF< 3 > &sigTr, double s1, double s2,
                                               double kappa, double deltaLambda) const
{
    // Consistent linearization of one converged return, see "Algorithmic
    // stiffness matrix for plane stress" in the hand-off note / algoCDPM.tex.
    // Stage 1 maps a change of the Cartesian trial stress on changes of the
    // principal trial stresses (matrix B) and of the principal direction
    // (vector m); stage 2 maps those on changes of the final principal
    // stresses and of the hardening variable through the upper left 3x3 block
    // of the inverse Jacobi matrix; stage 3 rotates the final principal
    // stresses back (matrix A, with the rotation term eta aPhi m^T).
    double s1Tr, s2Tr, c, sn;
    computePrincipalStress_PlaneStress(sigTr, s1Tr, s2Tr, c, sn);

    const auto basis = computePlaneStressBasis(c, sn);
    const auto &B = basis.B;
    const auto &A = basis.A;
    const auto &mVec = basis.mVec;
    const auto &aPhi = basis.aPhi;

    // Upper left 3x3 block of the inverse Jacobi matrix at the converged
    // state. The adjustments of the Newton iteration (clipped dF/dKappa,
    // reduced system) do not matter here: at a converged state dF/dKappa <= 0
    // and the reduced-system trigger is not satisfied, so the Jacobi matrix
    // coincides with the exact one.
    auto invariants = computeInvariants_PlaneStress(s1, s2);
    auto J = computeJacobian_PlaneStress(invariants, kappa, deltaLambda);
    auto Jinv = inv(J);

    FloatMatrixF< 2, 2 >M;
    FloatArrayF< 2 >wSigma, wKappa;
    for ( int i = 1; i <= 2; i++ ) {
        for ( int j = 1; j <= 2; j++ ) {
            M.at(i, j) = Jinv.at(i, j);
        }
        wSigma[i - 1] = Jinv.at(i, 3);
        wKappa[i - 1] = Jinv.at(3, i);
    }

    // Scaling of the rotation term. For an (almost) equibiaxial trial state
    // the principal direction is arbitrary and eta becomes 0/0; the response
    // is then symmetric with respect to rotation and eta is replaced by its
    // limit M11 - M12. By construction s1Tr >= s2Tr.
    double eta;
    if ( s1Tr - s2Tr > CDPM2_TOL * this->fc ) {
        eta = ( s1 - s2 ) / ( s1Tr - s2Tr );
    } else {
        eta = M.at(1, 1) - M.at(1, 2);
    }

    PlaneStressLinearization lin;
    lin.T = dot(A, dot(M, B) ) + dyad(aPhi, mVec) * eta;
    lin.t = dot(A, wSigma);
    lin.n = Tdot(B, wKappa);
    lin.mu = Jinv.at(3, 3);
    return lin;
}


void
ConcreteDPM2::computePrincipalStress_PlaneStress(const FloatArrayF< 3 > &s, double &s1, double &s2, double &c, double &sn) const
{
    // Closed form 2x2 eigenvalue problem. Deliberately not sorted by magnitude:
    // s1 = cm + R is always >= s2 = cm - R, which the sign-function based Lode
    // angle derivatives above rely on implicitly (do not reorder downstream).
    double sx = s[0], sy = s[1], txy = s[2];
    double cm = 0.5 * ( sx + sy );
    double R = sqrt(0.25 * ( sx - sy ) * ( sx - sy ) + txy * txy);
    s1 = cm + R;
    s2 = cm - R;

    double phi = 0.5 * atan2(2. * txy, sx - sy);
    c = cos(phi);
    sn = sin(phi);
}


FloatArrayF< 3 >
ConcreteDPM2::transformPrincipalToGlobal_PlaneStress(double s1, double s2, double c, double sn) const
{
    return {
        s1 * c * c + s2 * sn * sn,
        s1 * sn * sn + s2 * c * c,
        ( s1 - s2 ) * sn * c
    };
}


FloatMatrixF< 3, 3 >
ConcreteDPM2::givePlaneStressElasticStiffness() const
{
    double Estar = this->eM / ( 1. - this->nu * this->nu );

    FloatMatrixF< 3, 3 >D;
    D.at(1, 1) = Estar;
    D.at(1, 2) = Estar * this->nu;
    D.at(2, 1) = Estar * this->nu;
    D.at(2, 2) = Estar;
    D.at(3, 3) = Estar * ( 1. - this->nu ) / 2.;
    return D;
}


FloatMatrixF< 3, 3 >
ConcreteDPM2::givePlaneStressElasticCompliance() const
{
    FloatMatrixF< 3, 3 >C;
    C.at(1, 1) = 1. / this->eM;
    C.at(1, 2) = -this->nu / this->eM;
    C.at(2, 1) = -this->nu / this->eM;
    C.at(2, 2) = 1. / this->eM;
    C.at(3, 3) = 2. * ( 1. + this->nu ) / this->eM;
    return C;
}


FloatArrayF< 6 >
ConcreteDPM2::embedPlaneStress(const FloatArrayF< 3 > &v, double zz)
{
    return {
        v[0], v[1], zz, 0., 0., v[2]
    };
}


FloatArrayF< 6 >
ConcreteDPM2::computeNominalStress(const FloatArrayF< 6 > &strain6,
                                   const FloatArrayF< 6 > &effStress6,
                                   const FloatMatrixF< 6, 6 > &D,
                                   double dt,
                                   GaussPoint *gp,
                                   TimeStep *tStep,
                                   double &alpha) const
{
    // Same damage split as in giveRealStressVector_3d, shared so the plane
    // stress driver does not duplicate the damFlag switch.
    FloatArrayF< 6 >effectiveStressTension;
    FloatArrayF< 6 >effectiveStressCompression;
    FloatArrayF< 6 >stress;

    alpha = 0.;

    if ( this->damageFlag != 0 ) {
        alpha = computeAlpha(effectiveStressTension, effectiveStressCompression, effStress6);
        auto damages = computeDamage(strain6, D, dt, gp, tStep, alpha, effStress6);

        if ( this->damageFlag == 1 ) {
            stress = effectiveStressTension * ( 1. - damages.at(1) ) + effectiveStressCompression * ( 1. - damages.at(2) );
        } else if ( this->damageFlag == 2 ) {
            stress = effStress6 * ( 1. - ( 1. - alpha ) * damages.at(1) ) * ( 1. - alpha * damages.at(2) );
        } else if ( this->damageFlag == 3 ) {
            stress = effStress6 * ( 1. - damages.at(1) );
        } else {
            OOFEM_ERROR("Unknown value of damage flag. Must be 0, 1, 2 or 3");
        }
    } else {
        stress = effStress6;
    }

    return stress;
}


double
ConcreteDPM2::performRegularReturn_PlaneStress(double &s1, double &s2, double &deltaLambda,
                                               ConcreteDPM2_ReturnResult &returnResult,
                                               double kappaP,
                                               int *iterationsOut) const
{
    const double s1Tr = s1;
    const double s2Tr = s2;
    const double kappaTr = kappaP;

    double tempKappa = kappaP;
    deltaLambda = 0.;

    const double Estar = this->eM / ( 1. - this->nu * this->nu );

    auto inv = computeInvariants_PlaneStress(s1, s2);

    FloatArrayF< 4 >residuals;
    residuals[3] = computeYieldValue(inv.sig, inv.rho, inv.theta, tempKappa);

    double normOfResiduals = 1.;
    int iterationCount = 0;

    while ( normOfResiduals > yieldTol ) {
        iterationCount++;
        if ( iterationCount >= newtonIter ) {
            returnResult = RR_NotConverged;
            if ( iterationsOut ) { *iterationsOut = iterationCount; }
            return kappaP;
        }

        auto residualsNorm = residuals;
        residualsNorm[0] /= this->fc;
        residualsNorm[1] /= this->fc;
        normOfResiduals = norm(residualsNorm);

        if ( std::isnan(normOfResiduals) ) {
            returnResult = RR_NotConverged;
            if ( iterationsOut ) { *iterationsOut = iterationCount; }
            return kappaP;
        }

        if ( normOfResiduals > yieldTol ) {
            auto jacobian = computeJacobian_PlaneStress(inv, tempKappa, deltaLambda);

            // If kappa is still below 1 but the current stress estimate already
            // violates the FULLY HARDENED (kappa=1) surface, hardening alone
            // cannot resolve the violation: dF/dKappa is then typically positive
            // (see hand-off note / algoCDPM.tex), which makes the coupled 4x4
            // solve predict a spurious negative deltaLambda in the kappa-Delta
            // Lambda block and can derail the Newton iteration entirely. In that
            // regime, freeze kappa and solve the reduced 3x3 system (s1, s2,
            // deltaLambda only; rows/cols 1, 2, 4) instead, then bring kappa back
            // into consistency with the now-known deltaLambda using the 3rd
            // equation, capped at 1 so kappa cannot itself overshoot past the
            // point where the ordinary coupled iteration takes back over.
            // psreturn 0 and 2 take this branch; 1 and 3 always use the
            // coupled 4x4 solve (see psReturnFlag).
            const bool branchEnabled = ( this->psReturnFlag == 0 ) ||
                                       ( this->psReturnFlag == 2 );
            const bool pathological = branchEnabled &&
                                      ( tempKappa < 1. ) &&
                                      ( computeYieldValue(inv.sig, inv.rho, inv.theta, 1.) > 0. );

            if ( pathological ) {
                FloatMatrixF< 3, 3 >jacobian3;
                FloatArrayF< 3 >residuals3;
                static const int idx[3] = { 1, 2, 4 };
                for ( int ii = 0; ii < 3; ii++ ) {
                    residuals3[ii] = residuals[idx[ii] - 1];
                    for ( int jj = 0; jj < 3; jj++ ) {
                        jacobian3.at(ii + 1, jj + 1) = jacobian.at(idx[ii], idx[jj]);
                    }
                }

                FloatArrayF< 3 >delta3;
                try {
                    delta3 = solve(jacobian3, residuals3);
                } catch ( ... ) {
                    returnResult = RR_NotConverged;
                    if ( iterationsOut ) { *iterationsOut = iterationCount; }
                    return kappaP;
                }

                s1 -= delta3[0];
                s2 -= delta3[1];
                deltaLambda -= delta3[2];
                deltaLambda = max(deltaLambda, 0.);

                if ( deltaLambda > 0. ) {
                    auto invNew = computeInvariants_PlaneStress(s1, s2);
                    double kOldKappa = computeDKappaDDeltaLambda(invNew.sig, invNew.rho, invNew.theta, tempKappa);
                    tempKappa = min(kappaTr + deltaLambda * kOldKappa, 1.);
                }
            } else {
                FloatArrayF< 4 >delta;
                try {
                    delta = solve(jacobian, residuals);
                } catch ( ... ) {
                    returnResult = RR_NotConverged;
                    if ( iterationsOut ) { *iterationsOut = iterationCount; }
                    return kappaP;
                }

                s1 -= delta[0];
                s2 -= delta[1];
                tempKappa -= delta[2];
                deltaLambda -= delta[3];
                deltaLambda = max(deltaLambda, 0.);
            }

            inv = computeInvariants_PlaneStress(s1, s2);

            auto g = computeDGDPrincipal_PlaneStress(inv, tempKappa);
            double k = computeDKappaDDeltaLambda(inv.sig, inv.rho, inv.theta, tempKappa);

            residuals[0] = s1 + deltaLambda * Estar * ( g[0] + this->nu * g[1] ) - s1Tr;
            residuals[1] = s2 + deltaLambda * Estar * ( this->nu * g[0] + g[1] ) - s2Tr;
            residuals[2] = tempKappa - deltaLambda * k - kappaTr;
            residuals[3] = computeYieldValue(inv.sig, inv.rho, inv.theta, tempKappa);
        }
    }

    returnResult = RR_Converged;
    if ( iterationsOut ) { *iterationsOut = iterationCount; }
    return tempKappa;
}


FloatArrayF< 3 >
ConcreteDPM2::performPlasticityReturn_PlaneStress_Monotone(GaussPoint *gp, const FloatArrayF< 3 > &strain) const
{
    // Same return mapping as performPlasticityReturn_PlaneStress, but the
    // strain subdivision is parametrised by a scalar fraction of the total
    // increment, so that "depth" is well defined and can be held monotone:
    //
    //   eps(t) = epsStart + t * (strain - epsStart),   t in [0, 1]
    //
    // The subincrement size h = 0.5^depth never grows, neither within this
    // call nor relative to the depth this Gauss point needed at the previous
    // global iteration of the same time step (held in the status). The
    // default routine instead restarts from depth 0 every global iteration
    // and jumps back to the full remaining increment after each successful
    // subincrement, both of which let the depth fall again.
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    const auto &epsP6 = status->givePlasticStrain();
    double kappa = status->giveKappaP();

    FloatArrayF< 3 >epsP = {
        epsP6[0], epsP6[1], epsP6[5]
    };
    double epsPz = epsP6[2];

    const auto &reducedStrain6 = status->giveReducedStrain();
    const FloatArrayF< 3 >epsStart = {
        reducedStrain6[0], reducedStrain6[1], reducedStrain6[5]
    };
    const auto dEps = strain - epsStart;

    auto Dps = givePlaneStressElasticStiffness();
    auto Cps = givePlaneStressElasticCompliance();

    double dLambdaTot = 0.;

    // Algorithmic tangent, propagated through the accepted subincrements by
    // the recursion (see "Propagation of derivatives through the substeps" in
    // the hand-off note / algoCDPM.tex)
    //
    //   D_j   = T_j (D_{j-1} + h_j De) + t_j d_{j-1}^T
    //   d_j^T = n_j^T (D_{j-1} + h_j De) + mu_j d_{j-1}^T
    //
    // where Dalg = D_j is d sigma / d eps and dKappaDEps = d_j is
    // d kappa / d eps after the j-th subincrement. An elastic subincrement has
    // T = I, t = n = 0, mu = 1. Subincrements at levels deeper than
    // psTangentLevel are lumped into groups covering one segment of size
    // 2^-psTangentLevel each, and every group is linearized as if it were a
    // single return (an approximation; with the default psTangentLevel = 10 no
    // grouping ever occurs and the tangent is fully consistent). A group
    // always starts and ends at an integer multiple of the segment size,
    // because the subincrement size never grows and is always a power of 1/2.
    FloatMatrixF< 3, 3 >Dalg;
    FloatArrayF< 3 >dKappaDEps;
    bool tangentOk = true;
    const double segSize = pow(0.5, this->psTangentLevel);
    bool inGroup = false;
    bool groupPlastic = false;
    double groupH = 0., groupDLambda = 0.;
    FloatArrayF< 3 >groupStartSigma;

    // pssubcontrol 0 starts no coarser than the depth already needed in this
    // time step; pssubcontrol 1 always starts from the full increment and only
    // the within-call monotonicity is kept. The difference isolates the two
    // mechanisms: holding the substep size within one call, versus carrying
    // the depth across global iterations.
    int depth = ( this->psSubControlFlag == 0 ) ? status->giveSubdivisionDepth() : 0;
    const int depthAtEntry = status->giveSubdivisionDepth();
    double h = pow(0.5, depth);
    double tConv = 0.;

    int callIterations = 0;
    this->psStatsReturnCalls++;

    FloatArrayF< 3 >sigma = dot(Dps, epsStart - epsP);

    while ( tConv < 1. ) {
        const double tTarget = min(tConv + h, 1.);
        const auto epsTarget = epsStart + dEps * tTarget;

        // Stress at the last accepted state, kept for the tangent propagation:
        // a group of subincrements is linearized around the trial stress of
        // the whole group, which is built from the stress at the group start.
        const auto sigmaPrev = sigma;

        auto sigTr = dot(Dps, epsTarget - epsP);

        double s1, s2, c, sn;
        computePrincipalStress_PlaneStress(sigTr, s1, s2, c, sn);
        auto inv = computeInvariants_PlaneStress(s1, s2);

        double yieldValue = computeYieldValue(inv.sig, inv.rho, inv.theta, kappa);

        ConcreteDPM2_ReturnResult returnResult = RR_NotConverged;
        double dLambda = 0.;
        double kappaNew = kappa;

        if ( yieldValue <= 0. ) {
            sigma = sigTr;
            returnResult = RR_Converged;
        } else {
            int returnIterations = 0;
            kappaNew = performRegularReturn_PlaneStress(s1, s2, dLambda, returnResult, kappa, &returnIterations);
            callIterations += returnIterations;
            if ( returnResult == RR_Converged ) {
                sigma = transformPrincipalToGlobal_PlaneStress(s1, s2, c, sn);
                inv = computeInvariants_PlaneStress(s1, s2);
            }
        }

        if ( returnResult == RR_Converged ) {
            const bool plasticSubstep = ( yieldValue > 0. );
            const double hAccepted = tTarget - tConv;
            kappa = kappaNew;
            epsP = epsTarget - dot(Cps, sigma);
            epsPz += dLambda * computeDGDSigmaZ_PlaneStress(inv, kappa);
            dLambdaTot += dLambda;
            tConv = tTarget;
            // h deliberately unchanged: the subincrement never grows again.

            if ( tangentOk ) {
                try {
                    if ( h >= segSize ) {
                        // Within the consistency level: one recursion step per
                        // subincrement. For a plastic subincrement, s1 and s2
                        // hold the converged principal stresses of its return.
                        auto Dtrial = Dalg + Dps * hAccepted;
                        if ( plasticSubstep ) {
                            auto lin = computeLinearization_PlaneStress(sigTr, s1, s2, kappa, dLambda);
                            Dalg = dot(lin.T, Dtrial) + dyad(lin.t, dKappaDEps);
                            dKappaDEps = Tdot(Dtrial, lin.n) + dKappaDEps * lin.mu;
                        } else {
                            Dalg = Dtrial;
                        }
                    } else {
                        // Deeper than the consistency level: lump into the
                        // group covering the current segment.
                        if ( !inGroup ) {
                            inGroup = true;
                            groupPlastic = false;
                            groupH = 0.;
                            groupDLambda = 0.;
                            groupStartSigma = sigmaPrev;
                        }
                        groupH += hAccepted;
                        groupDLambda += dLambda;
                        groupPlastic = groupPlastic || plasticSubstep;

                        // Close the group at segment boundaries, i.e. at
                        // integer multiples of segSize. All quantities are
                        // multiples of 2^-10, so the test is exact in binary
                        // floating point.
                        double q = tConv / segSize;
                        if ( q == floor(q) ) {
                            auto Dtrial = Dalg + Dps * groupH;
                            if ( groupPlastic ) {
                                auto sigTrGroup = groupStartSigma + dot(Dps, dEps) * groupH;
                                double gs1, gs2, gc, gsn;
                                computePrincipalStress_PlaneStress(sigma, gs1, gs2, gc, gsn);
                                auto lin = computeLinearization_PlaneStress(sigTrGroup, gs1, gs2, kappa, groupDLambda);
                                Dalg = dot(lin.T, Dtrial) + dyad(lin.t, dKappaDEps);
                                dKappaDEps = Tdot(Dtrial, lin.n) + dKappaDEps * lin.mu;
                            } else {
                                // Group of elastic subincrements only: exact.
                                Dalg = Dtrial;
                            }
                            inGroup = false;
                        }
                    }
                } catch ( ... ) {
                    // Singular Jacobi matrix at a converged state should not
                    // happen; keep integrating the stress and leave the
                    // previously stored stiffness (or the elastic fallback)
                    // in place for this evaluation.
                    tangentOk = false;
                }
            }
        } else {
            depth++;
            h *= 0.5;
            if ( depth > 10 ) {
                OOFEM_LOG_INFO("ConcreteDPM2::performPlasticityReturn_PlaneStress: element %d deleted, plastic return did not converge.\n", gp->giveElement()->giveNumber() );
                this->psStatsIterTotal += callIterations;
                this->psStatsIterMaxCall = max(this->psStatsIterMaxCall, callIterations);
                this->psStatsSubdivCalls++;
                this->psStatsSubincTotal += depth;
                this->psStatsSubdivMax = max(this->psStatsSubdivMax, depth);
                this->psStatsDeleted++;
                status->setSubdivisionDepth(depth);
                status->setTempDeletionFlag(1);
                status->letTempPlasticStrainBe(embedPlaneStress(epsP, epsPz) );
                status->letTempKappaPBe(kappa);
                status->letDeltaLambdaBe(dLambdaTot);
                return FloatArrayF< 3 >();
            }
        }
    }

    this->psStatsIterTotal += callIterations;
    this->psStatsIterMaxCall = max(this->psStatsIterMaxCall, callIterations);
    if ( depth > 0 ) {
        this->psStatsSubdivCalls++;
        this->psStatsSubincTotal += depth;
        this->psStatsSubdivMax = max(this->psStatsSubdivMax, depth);
    }
    if ( depth != depthAtEntry ) {
        this->psStatsDepthChanges++;
    }
    status->setSubdivisionDepth(depth);

    if ( tangentOk ) {
        status->letPlaneStressTangentBe(Dalg);
    }

    status->letTempPlasticStrainBe(embedPlaneStress(epsP, epsPz) );
    status->letTempKappaPBe(kappa);
    status->letDeltaLambdaBe(dLambdaTot);

    return sigma;
}


FloatArrayF< 3 >
ConcreteDPM2::performPlasticityReturn_PlaneStress(GaussPoint *gp, const FloatArrayF< 3 > &strain) const
{
    if ( this->psSubControlFlag != 2 ) {
        return performPlasticityReturn_PlaneStress_Monotone(gp, strain);
    }

    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    const auto &epsP6 = status->givePlasticStrain();
    double kappa = status->giveKappaP();

    FloatArrayF< 3 >epsP = {
        epsP6[0], epsP6[1], epsP6[5]
    };
    double epsPz = epsP6[2];

    const auto &reducedStrain6 = status->giveReducedStrain();
    FloatArrayF< 3 >epsConv = {
        reducedStrain6[0], reducedStrain6[1], reducedStrain6[5]
    };

    // Plastic strain at the beginning of the step, kept for the linearization
    // of the whole increment below.
    const FloatArrayF< 3 >epsPStart = epsP;

    auto epsTarget = strain;
    double dLambdaTot = 0.;

    auto Dps = givePlaneStressElasticStiffness();
    auto Cps = givePlaneStressElasticCompliance();

    ConcreteDPM2_ReturnResult returnResult = RR_NotConverged;
    int subIncrementFlag = 0;
    int subincrementcounter = 0;

    // Per-call local iteration total, folded into the per-step statistics
    // below. Counts every Newton iteration this Gauss point spends, including
    // those in subincrements that were later discarded.
    int callIterations = 0;
    this->psStatsReturnCalls++;

    FloatArrayF< 3 >sigma;


    while ( returnResult == RR_NotConverged || subIncrementFlag == 1 ) {
        auto sigTr = dot(Dps, epsTarget - epsP);

        double s1, s2, c, sn;
        computePrincipalStress_PlaneStress(sigTr, s1, s2, c, sn);
        auto inv = computeInvariants_PlaneStress(s1, s2);

        double yieldValue = computeYieldValue(inv.sig, inv.rho, inv.theta, kappa);

        double dLambda = 0.;
        if ( yieldValue <= 0. ) {
            // Elastic (sub)step: accept it directly. Unlike the 3d loop, which
            // resets the plastic strain and breaks (discarding the rest of the
            // increment) when a sub-step turns out elastic, this is treated here
            // as a converged (sub)step so the remaining strain is not dropped.
            sigma = sigTr;
            returnResult = RR_Converged;
        } else {
            int returnIterations = 0;
            kappa = performRegularReturn_PlaneStress(s1, s2, dLambda, returnResult, kappa, &returnIterations);
            callIterations += returnIterations;
            if ( returnResult == RR_Converged ) {
                sigma = transformPrincipalToGlobal_PlaneStress(s1, s2, c, sn);
                inv = computeInvariants_PlaneStress(s1, s2);
            }
        }

        if ( returnResult == RR_Converged ) {
            epsP = epsTarget - dot(Cps, sigma);
            epsPz += dLambda * computeDGDSigmaZ_PlaneStress(inv, kappa);
            dLambdaTot += dLambda;
        }

        if ( returnResult == RR_NotConverged ) {
            subincrementcounter++;
            if ( subincrementcounter > 10 ) {
                OOFEM_LOG_INFO("ConcreteDPM2::performPlasticityReturn_PlaneStress: element %d deleted, plastic return did not converge.\n", gp->giveElement()->giveNumber() );
                this->psStatsIterTotal += callIterations;
                this->psStatsIterMaxCall = max(this->psStatsIterMaxCall, callIterations);
                this->psStatsSubdivCalls++;
                this->psStatsSubincTotal += subincrementcounter;
                this->psStatsSubdivMax = max(this->psStatsSubdivMax, subincrementcounter);
                this->psStatsDeleted++;

                status->setTempDeletionFlag(1);
                status->letTempPlasticStrainBe(embedPlaneStress(epsP, epsPz) );
                status->letTempKappaPBe(kappa);
                status->letDeltaLambdaBe(dLambdaTot);
                return FloatArrayF< 3 >();
            }

            subIncrementFlag = 1;
            epsTarget = epsConv + ( epsTarget - epsConv ) * 0.5;
        } else if ( subIncrementFlag == 0 ) {
            break;
        } else {
            subIncrementFlag = 0;
            returnResult = RR_NotConverged;
            epsConv = epsTarget;
            epsTarget = strain;
        }
    }


    this->psStatsIterTotal += callIterations;
    this->psStatsIterMaxCall = max(this->psStatsIterMaxCall, callIterations);
    if ( subincrementcounter > 0 ) {
        this->psStatsSubdivCalls++;
        this->psStatsSubincTotal += subincrementcounter;
        this->psStatsSubdivMax = max(this->psStatsSubdivMax, subincrementcounter);
    }
    // Diagnostic only: does the depth differ from the one this Gauss point
    // used at the previous global iteration of this step? That change is what
    // makes the returned stress discontinuous in the strain.
    if ( subincrementcounter != status->giveSubdivisionDepth() ) {
        this->psStatsDepthChanges++;
    }
    status->setSubdivisionDepth(subincrementcounter);

    // Algorithmic tangent. This legacy loop has no scalar subdivision
    // parametrisation to propagate derivatives through, so the whole strain
    // increment is linearized as one return at the final state with the
    // summed plastic multiplier (the pstangentlevel = 0 approximation of the
    // hand-off note); this is exact whenever no subdivision was needed, which
    // is the common case.
    if ( dLambdaTot > 0. ) {
        try {
            auto sigTrTotal = dot(Dps, strain - epsPStart);
            double gs1, gs2, gc, gsn;
            computePrincipalStress_PlaneStress(sigma, gs1, gs2, gc, gsn);
            auto lin = computeLinearization_PlaneStress(sigTrTotal, gs1, gs2, kappa, dLambdaTot);
            status->letPlaneStressTangentBe(dot(lin.T, Dps) );
        } catch ( ... ) {
            // Singular Jacobi matrix: keep the previously stored stiffness
            // (or the elastic fallback).
        }
    } else {
        status->letPlaneStressTangentBe(Dps);
    }

    status->letTempPlasticStrainBe(embedPlaneStress(epsP, epsPz) );
    status->letTempKappaPBe(kappa);
    status->letDeltaLambdaBe(dLambdaTot);

    return sigma;
}


void
ConcreteDPM2::reportPlaneStressStats(int stepNumber) const
{
    if ( this->psStatsFlag && this->psStatsReturnCalls > 0 ) {
        OOFEM_LOG_INFO("CDPM2 plane-stress local return, step %d: "
                       "calls %ld, iterations %ld (mean %.2f, worst call %d), "
                       "subdividing calls %ld, subincrements %ld (deepest %d), depth changes %ld, deleted %ld\n",
                       this->psStatsStep,
                       this->psStatsReturnCalls,
                       this->psStatsIterTotal,
                       (double) this->psStatsIterTotal / (double) this->psStatsReturnCalls,
                       this->psStatsIterMaxCall,
                       this->psStatsSubdivCalls,
                       this->psStatsSubincTotal,
                       this->psStatsSubdivMax,
                       this->psStatsDepthChanges,
                       this->psStatsDeleted);
    }

    this->psStatsReturnCalls = 0;
    this->psStatsIterTotal = 0;
    this->psStatsIterMaxCall = 0;
    this->psStatsSubdivCalls = 0;
    this->psStatsSubincTotal = 0;
    this->psStatsSubdivMax = 0;
    this->psStatsDepthChanges = 0;
    this->psStatsDeleted = 0;
    this->psStatsStep = stepNumber;
}


FloatArrayF< 3 >
ConcreteDPM2::giveRealStressVector_PlaneStress(const FloatArrayF< 3 > &fullStrainVector, GaussPoint *gp, TimeStep *tStep) const
{
    // Flush the previous step's local-return statistics on the first Gauss
    // point call of a new step. tStep is already to hand, so this costs one
    // integer comparison per call.
    if ( tStep && tStep->giveNumber() != this->psStatsStep ) {
        this->reportPlaneStressStats(tStep->giveNumber() );
    }

    if ( oldPlaneStressFlag ) {
        // Legacy generic approach (pre-existing in OOFEM): iterate the
        // out-of-plane strain on top of the full 3d return mapping, instead
        // of the dedicated plane-stress algorithm below. Selectable from the
        // input file (oldps 1) for comparative studies.
        return StructuralMaterial::giveRealStressVector_PlaneStress(fullStrainVector, gp, tStep);
    }

    // The plane-stress return does not scale the strengths by the rate factor.
    if ( this->strengthRateType > 0 ) {
        OOFEM_ERROR("sratetype > 0 is not available for the plane-stress return; use oldps 1");
    }

    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    status->initTempStatus();

    if ( status->giveTempDeletionFlag() == 1 ) {
        FloatArrayF< 3 >stress;
        status->letTempStressVectorBe(embedPlaneStress(stress) );
        return stress;
    }

    FloatArray strainR;
    this->giveStressDependentPartOfStrainVector(strainR, gp, FloatArray(fullStrainVector), tStep, VM_Total);
    FloatArrayF< 3 >strainVector(strainR);

    double dt = deltaTime;
    if ( dt == -1 ) {
        if ( tStep->giveTimeIncrement() == 0 ) { //Problem with the first step. For some reason the time increment is zero
            dt = 1.;
        } else {
            dt = tStep->giveTimeIncrement();
        }
    }

    auto effectiveStress3 = performPlasticityReturn_PlaneStress(gp, strainVector);

    double epsZ = -this->nu / this->eM * ( effectiveStress3[0] + effectiveStress3[1] ) + status->giveTempPlasticStrain()[2];
    auto strain6 = embedPlaneStress(strainVector, epsZ);
    status->letTempReducedStrainBe(strain6);

    auto effectiveStress6 = embedPlaneStress(effectiveStress3);

    auto D6 = this->linearElasticMaterial.give3dMaterialStiffnessMatrix(ElasticStiffness, gp, tStep);
    double alpha = 0.;
    auto stress6 = computeNominalStress(strain6, effectiveStress6, D6, dt, gp, tStep, alpha);

    FloatArrayF< 3 >stress = {
        stress6[0], stress6[1], stress6[5]
    };

    status->letTempStrainVectorBe(embedPlaneStress(fullStrainVector, epsZ) );
    status->letTempAlphaBe(alpha);
    status->letTempStressVectorBe(stress6);
    status->letTempEffectiveStressBe(effectiveStress6);
#ifdef keep_track_of_dissipated_energy
    double gf = pow(ft, 2) / this->eM; //rough estimation only for this purpose
    status->computeWork(gp, gf);
#endif
    assignStateFlag(gp);
    return stress;
}


double
ConcreteDPM2::computeRFunction(double theta) const
{
    const double u = cos(theta);
    const double e2 = 1. - ecc * ecc;
    const double b = 2. * ecc - 1.;
    const double num = 4. * e2 * u * u + b * b;
    const double root = sqrt(4. * e2 * u * u + 5. * ecc * ecc - 4. * ecc);
    return num / ( 2. * e2 * u + b * root );
}


double
ConcreteDPM2::computeDRFunctionDTheta(double theta) const
{
    // r = N(u)/D(u) with u = cos(theta), so dr/dtheta = -sin(theta) r'(u).
    const double u = cos(theta);
    const double e2 = 1. - ecc * ecc;
    const double b = 2. * ecc - 1.;
    const double N = 4. * e2 * u * u + b * b;
    const double S = 4. * e2 * u * u + 5. * ecc * ecc - 4. * ecc;
    const double root = sqrt(S);
    const double D = 2. * e2 * u + b * root;
    const double dN = 8. * e2 * u;
    const double dD = 2. * e2 + b * 4. * e2 * u / root;
    return -sin(theta) * ( dN * D - N * dD ) / ( D * D );
}


FloatArrayF< 4 >
ConcreteDPM2::computeDEquivStrainDZ_PlaneStress(const PlaneStressInvariants &inv) const
{
    // The equivalent strain is the positive root of
    // 3 rho^2/(2 fc^2) + m qt chi - qt^2 = 0 with qt = epsTilde/e0, so its
    // derivative follows from implicit differentiation. The bracket below is
    // the derivative of the yield function with respect to sigmaBar_i taken at
    // qh1 = 1 and qh2 = qt.
    const double epsTilde = computeEquivalentStrain(inv.sig, inv.rho, inv.theta);
    const double qt = epsTilde / e0;
    const double r = computeRFunction(inv.theta);
    const double dr = computeDRFunctionDTheta(inv.theta);
    const double chi = inv.rho * r / ( sqrt(6.) * fc ) + inv.sig / fc;

    const double denom = 2. * qt - m * chi;
    FloatArrayF< 4 >answer;
    if ( fabs(denom) < 1.e-20 ) {
        return answer;
    }

    const double cRho = 3. * inv.rho / ( fc * fc ) + m * qt * r / ( sqrt(6.) * fc );
    const double cTheta = m * qt * inv.rho * dr / ( sqrt(6.) * fc );
    for ( int i = 0; i < 2; i++ ) {
        answer[i] = e0 / denom * ( m * qt / ( 3. * fc ) + cRho * inv.dRho[i] + cTheta * inv.dTheta[i] );
    }
    return answer;
}


FloatArrayF< 4 >
ConcreteDPM2::computeDAlphaCDZ_PlaneStress(double s1, double s2) const
{
    // Under plane stress alpha_c is 0 if s2 >= 0, 1 if s1 <= 0, and
    // s2^2/(s1^2 + s2^2) in between; only in that last case does it vary.
    FloatArrayF< 4 >answer;
    if ( s2 >= 0. || s1 <= 0. ) {
        return answer;
    }

    const double sq = s1 * s1 + s2 * s2;
    if ( sq < 1.e-20 ) {
        return answer;
    }
    const double factor = 2. * s1 * s2 / ( sq * sq );
    answer[0] = -factor * s2;
    answer[1] = factor * s1;
    return answer;
}


FloatArrayF< 4 >
ConcreteDPM2::computeDDuctilityDamageDZ_PlaneStress(const PlaneStressInvariants &inv) const
{
    // x_s = 1 + (As - 1) Rs^Bs with Rs = -sqrt(6) sigma_V/rho for a negative
    // mean stress and Rs = 0 otherwise, so x_s is constant in tension.
    FloatArrayF< 4 >answer;
    if ( inv.sig >= 0. || inv.rho < 1.e-16 ) {
        return answer;
    }

    const double Rs = -sqrt(6.) * inv.sig / inv.rho;
    if ( Rs <= 0. ) {
        return answer;
    }
    const double dxsDRs = ( ASoft - 1. ) * BSoft * pow(Rs, BSoft - 1.);
    for ( int i = 0; i < 2; i++ ) {
        double dRsDsi = -sqrt(6.) * ( 1. / ( 3. * inv.rho ) - inv.sig / ( inv.rho * inv.rho ) * inv.dRho[i] );
        answer[i] = dxsDRs * dRsDsi;
    }
    return answer;
}


double
ConcreteDPM2::computeBetaC_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    const double rho = max(inv.rho, 1.e-16);
    return ft * computeHardeningTwo(kappa) * sqrt(2. / 3.) /
           ( rho * sqrt(1. + 2. * dilationConst * dilationConst) );
}


FloatArrayF< 4 >
ConcreteDPM2::computeDBetaCDZ_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    // beta_c is proportional to qh2/rho, so its logarithmic derivative is
    // -d rho/rho in the stress components and H2/qh2 in the hardening variable.
    FloatArrayF< 4 >answer;
    if ( inv.rho < 1.e-16 ) {
        return answer;
    }

    const double betaC = computeBetaC_PlaneStress(inv, kappa);
    const double qh2 = computeHardeningTwo(kappa);
    answer[0] = -betaC * inv.dRho[0] / inv.rho;
    answer[1] = -betaC * inv.dRho[1] / inv.rho;
    if ( fabs(qh2) > 1.e-20 ) {
        answer[2] = betaC * computeHardeningTwoPrime(kappa) / qh2;
    }
    return answer;
}


double
ConcreteDPM2::computeGamma_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    // Norm of the gradient of the plastic potential with respect to the stress
    // tensor. The potential does not depend on the Lode angle, so only the two
    // invariant derivatives enter.
    auto dG = computeDGDInv(inv.sig, inv.rho, kappa);
    return sqrt(dG.at(1) * dG.at(1) / 3. + dG.at(2) * dG.at(2) );
}


FloatArrayF< 4 >
ConcreteDPM2::computeDGammaDZ_PlaneStress(const PlaneStressInvariants &inv, double kappa) const
{
    FloatArrayF< 4 >answer;

    auto dG = computeDGDInv(inv.sig, inv.rho, kappa);
    const double gamma = sqrt(dG.at(1) * dG.at(1) / 3. + dG.at(2) * dG.at(2) );
    if ( gamma < 1.e-20 ) {
        return answer;
    }

    auto ddG = computeDDGDDInv(inv.sig, inv.rho, kappa);
    auto ddGDKappa = computeDDGDInvDKappa(inv.sig, inv.rho, kappa);

    const double dGammaDSig = ( dG.at(1) * ddG.at(1, 1) / 3. + dG.at(2) * ddG.at(1, 2) ) / gamma;
    const double dGammaDRho = ( dG.at(1) * ddG.at(1, 2) / 3. + dG.at(2) * ddG.at(2, 2) ) / gamma;
    answer[2] = ( dG.at(1) * ddGDKappa.at(1) / 3. + dG.at(2) * ddGDKappa.at(2) ) / gamma;

    for ( int i = 0; i < 2; i++ ) {
        answer[i] = dGammaDSig / 3. + inv.dRho[i] * dGammaDRho;
    }
    return answer;
}


double
ConcreteDPM2::computePsiDamage(double tempKappaD, double kappaD) const
{
    // Mirrors the factor used by computeDeltaPlasticStrainNormTension and its
    // compressive counterpart, including the relative tolerance on e0.
    const double threshold = e0 * ( 1. - yieldTolDamage );
    if ( tempKappaD < threshold ) {
        return 0.;
    }
    if ( kappaD >= threshold ) {
        return 1.;
    }
    if ( tempKappaD - kappaD < 1.e-20 ) {
        return 0.;
    }
    return max(0., 1. - ( e0 - kappaD ) / ( tempKappaD - kappaD ) );
}


FloatArrayF< 4 >
ConcreteDPM2::computeDPsiDamageDZ(double tempKappaD, double kappaD, const FloatArrayF< 4 > &dKappaD) const
{
    // psi is constant except in the step that crosses the threshold, where
    // psi = (tempKappaD - e0)/(tempKappaD - kappaD) and only tempKappaD varies.
    FloatArrayF< 4 >answer;
    const double threshold = e0 * ( 1. - yieldTolDamage );
    if ( tempKappaD < threshold || kappaD >= threshold ) {
        return answer;
    }
    const double d = tempKappaD - kappaD;
    if ( d < 1.e-20 || 1. - ( e0 - kappaD ) / d <= 0. ) {
        return answer;
    }
    return dKappaD * ( ( e0 - kappaD ) / ( d * d ) );
}


double
ConcreteDPM2::computeSofteningSlopeTension(double kappaD, double kappaOne, double kappaTwo,
                                           double le, double omega, double rateFactor) const
{
    // Same constants as computeDamageParamTension, so that the derivative
    // belongs to the curve that was actually used to evaluate omega.
    const double ftTemp = ft * ( 1. - yieldTolDamage );
    double wfMod = wf;
    double wfOneMod = wfOne;
    if ( strengthRateType > 0 ) {
        wfMod *= pow(rateFactor, energyRateExponent - 2.);
        wfOneMod *= pow(rateFactor, energyRateExponent - 2.);
    }

    if ( softeningType == 0 ) {
        return -ftTemp / wfMod;
    }

    if ( softeningType == 1 ) {
        // The branch is selected by the current crack opening, exactly as the
        // closed-form solution in computeDamageParamTension does.
        const double w = le * ( kappaOne + omega * kappaTwo );
        if ( w < wfOneMod ) {
            return -( ftTemp - ftOne ) / wfOneMod;
        }
        return -ftOne / ( wfMod - wfOneMod );
    }

    // Exponential law: sigma_t = ftTemp exp(-w/wf), so the slope is -sigma_t/wf,
    // and at the solution sigma_t equals the nominal stress (1 - omega) E kappa.
    return -( 1. - omega ) * eM * kappaD / wfMod;
}


FloatArrayF< 4 >
ConcreteDPM2::computeDOmegaTensionDZ(double kappaD, double kappaOne, double kappaTwo,
                                     double le, double omega, double rateFactor,
                                     const FloatArrayF< 4 > &dKappaD,
                                     const FloatArrayF< 4 > &dKappaOne,
                                     const FloatArrayF< 4 > &dKappaTwo) const
{
    FloatArrayF< 4 >answer;

    // No growth: omega was held at the previous value, at 1, or the threshold
    // was not reached, and then the damage does not respond to the strain.
    if ( kappaD <= e0 * ( 1. - yieldTolDamage ) || omega >= 1. || omega <= 0. ) {
        return answer;
    }

    const double slope = computeSofteningSlopeTension(kappaD, kappaOne, kappaTwo, le, omega, rateFactor);
    const double denom = eM * kappaD + slope * le * kappaTwo;
    if ( fabs(denom) < 1.e-20 ) {
        return answer;
    }

    for ( int i = 0; i < 4; i++ ) {
        answer[i] = ( ( 1. - omega ) * eM * dKappaD[i]
                      - slope * le * ( dKappaOne[i] + omega * dKappaTwo[i] ) ) / denom;
    }
    return answer;
}


FloatArrayF< 4 >
ConcreteDPM2::computeDOmegaCompressionDZ(double kappaD, double kappaOne, double kappaTwo,
                                         double omega, double rateFactor,
                                         const FloatArrayF< 4 > &dKappaD,
                                         const FloatArrayF< 4 > &dKappaOne,
                                         const FloatArrayF< 4 > &dKappaTwo) const
{
    FloatArrayF< 4 >answer;

    if ( damageFlag == 3 || kappaD <= e0 * ( 1. - yieldTolDamage ) || omega >= 1. || omega <= 0. ) {
        return answer;
    }

    double efCompressionMod = efCompression;
    if ( strengthRateType > 0 ) {
        efCompressionMod *= pow(rateFactor, energyRateExponent - 2.);
    }

    // Exponential law without the element size; sigma_c = (1 - omega) E kappa
    // at the solution, so the slope with respect to the inelastic strain is
    // -sigma_c/efc.
    const double sigmaC = ( 1. - omega ) * eM * kappaD;
    const double denom = eM * kappaD - sigmaC * kappaTwo / efCompressionMod;
    if ( fabs(denom) < 1.e-20 ) {
        return answer;
    }

    for ( int i = 0; i < 4; i++ ) {
        answer[i] = ( ( 1. - omega ) * eM * dKappaD[i]
                      + sigmaC / efCompressionMod * ( dKappaOne[i] + omega * dKappaTwo[i] ) ) / denom;
    }
    return answer;
}


ConcreteDPM2::PlaneStressBasis
ConcreteDPM2::computePlaneStressBasis(double c, double sn)
{
    const double c2 = c * c;
    const double sn2 = sn * sn;
    const double cos2phi = c2 - sn2;
    const double sin2phi = 2. * sn * c;

    PlaneStressBasis basis;

    // Rows: derivatives of the principal stresses with respect to the stress
    // vector in engineering notation (factor 2 on the shear term).
    basis.B.at(1, 1) = c2;
    basis.B.at(1, 2) = sn2;
    basis.B.at(1, 3) = sin2phi;
    basis.B.at(2, 1) = sn2;
    basis.B.at(2, 2) = c2;
    basis.B.at(2, 3) = -sin2phi;

    // Columns: Cartesian stress generated by a unit principal stress.
    basis.A.at(1, 1) = c2;
    basis.A.at(2, 1) = sn2;
    basis.A.at(3, 1) = sn * c;
    basis.A.at(1, 2) = sn2;
    basis.A.at(2, 2) = c2;
    basis.A.at(3, 2) = -sn * c;

    // delta phi = m . delta sigma / (s1 - s2), and the rotation changes the
    // stress by (s1 - s2) aPhi delta phi.
    basis.mVec = { -0.5 * sin2phi, 0.5 * sin2phi, cos2phi };
    basis.aPhi = { -sin2phi, sin2phi, cos2phi };

    return basis;
}


FloatArrayF< 3 >
ConcreteDPM2::computeNominalStress_PlaneStress(const FloatArrayF< 3 > &effStress,
                                              double omegaTension, double omegaCompression) const
{
    if ( damageFlag == 0 ) {
        return effStress;
    }

    if ( damageFlag == 3 ) {
        return effStress * ( 1. - omegaTension );
    }

    if ( damageFlag == 1 ) {
        // Each principal effective stress is reduced by the damage variable
        // that belongs to its sign. The sign test follows computeAlpha, which
        // assigns a vanishing principal stress to the positive part; since it
        // is then multiplied by zero, the choice only matters for the
        // derivative, and only at exactly zero.
        double s1, s2, c, sn;
        computePrincipalStress_PlaneStress(effStress, s1, s2, c, sn);
        double n1 = s1 * ( 1. - ( s1 >= 0. ? omegaTension : omegaCompression ) );
        double n2 = s2 * ( 1. - ( s2 >= 0. ? omegaTension : omegaCompression ) );
        return transformPrincipalToGlobal_PlaneStress(n1, n2, c, sn);
    }

    OOFEM_ERROR("the plane-stress damage reduction is implemented for damflag 0, 1 and 3 only, not for %d", damageFlag);
}


FloatMatrixF< 3, 3 >
ConcreteDPM2::computeDNominalDEffective_PlaneStress(const FloatArrayF< 3 > &effStress,
                                                    double omegaTension, double omegaCompression) const
{
    if ( damageFlag == 0 ) {
        return eye< 3 >();
    }

    if ( damageFlag == 3 ) {
        return eye< 3 >() * ( 1. - omegaTension );
    }

    if ( damageFlag == 1 ) {
        double s1, s2, c, sn;
        computePrincipalStress_PlaneStress(effStress, s1, s2, c, sn);
        const double f1 = 1. - ( s1 >= 0. ? omegaTension : omegaCompression );
        const double f2 = 1. - ( s2 >= 0. ? omegaTension : omegaCompression );

        // P_omega = A diag(f1, f2) B + (n1 - n2)/(s1 - s2) aPhi (x) m, the
        // second term accounting for the rotation of the principal axes. When
        // the principal stresses coincide, both carry the same damage variable
        // and the factor tends to the common value of f1 = f2, which makes
        // P_omega a multiple of the unit matrix.
        const auto basis = computePlaneStressBasis(c, sn);
        FloatMatrixF< 2, 2 >F;
        F.at(1, 1) = f1;
        F.at(2, 2) = f2;

        double eta;
        if ( fabs(s1 - s2) > 1.e-12 * ( fabs(s1) + fabs(s2) ) ) {
            eta = ( f1 * s1 - f2 * s2 ) / ( s1 - s2 );
        } else {
            eta = f1;
        }

        return dot(basis.A, dot(F, basis.B) ) + dyad(basis.aPhi, basis.mVec) * eta;
    }

    OOFEM_ERROR("the plane-stress damage reduction is implemented for damflag 0, 1 and 3 only, not for %d", damageFlag);
}


FloatMatrixF< 3, 3 >
ConcreteDPM2::symmetrizeIfRequested_PlaneStress(const FloatMatrixF< 3, 3 > &D) const
{
    if ( !this->symTangent ) {
        return D;
    }

    FloatMatrixF< 3, 3 >sym;
    for ( int i = 1; i <= 3; i++ ) {
        for ( int j = 1; j <= 3; j++ ) {
            sym.at(i, j) = 0.5 * ( D.at(i, j) + D.at(j, i) );
        }
    }
    return sym;
}


FloatMatrixF< 3, 3 >
ConcreteDPM2::computePlaneStressNumericalTangent(GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );
    FloatArray s6 = status->giveTempStrainVector();
    const FloatArrayF< 3 >strain = { s6.at(1), s6.at(2), s6.at(6) };
    const double dl = this->numTangentPert;

    FloatMatrixF< 3, 3 >answer;
    for ( int j = 1; j <= 3; j++ ) {
        auto sp = strain;
        auto sm = strain;
        sp.at(j) += dl;
        sm.at(j) -= dl;
        auto fp = this->giveRealStressVector_PlaneStress(sp, gp, tStep);
        auto fm = this->giveRealStressVector_PlaneStress(sm, gp, tStep);
        for ( int i = 1; i <= 3; i++ ) {
            answer.at(i, j) = ( fp.at(i) - fm.at(i) ) / ( 2. * dl );
        }
    }
    // Restore the temp state, which the perturbed evaluations overwrote.
    this->giveRealStressVector_PlaneStress(strain, gp, tStep);

    return answer;
}


bool
ConcreteDPM2::computePlaneStressConsistentTangent(GaussPoint *gp, const FloatMatrixF< 3, 3 > &dEffective,
                                                  FloatMatrixF< 3, 3 > &answer) const
{
    // damflag 1 splits the effective stress by the sign of its principal
    // values, damflag 3 reduces all of it by the tensile damage variable; both
    // fit the same formula, the second one with omega_t in place of both
    // damage variables. damflag 0 has no damage to differentiate and the
    // frozen-damage matrix is already exact, and damflag 2 would need the
    // derivative of its scalar factor, which does not exist yet.
    if ( damageFlag != 1 && damageFlag != 3 ) {
        return false;
    }

    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );

    // The derivative of the plastic strain increment rests on
    // ||d eps_p|| = deltaLambda * Gamma, which holds for a single return only.
    if ( status->giveSubdivisionDepth() > 0 || status->giveTempDeletionFlag() ) {
        return false;
    }

    const double rateFactor = giveCurrentRateFactor(gp);
    const double kappa = status->giveTempKappaP();
    const double deltaLambda = status->giveDeltaLambda();

    const auto &eff6 = status->giveTempEffectiveStress();
    const FloatArrayF< 3 >effStress = { eff6[0], eff6[1], eff6[5] };

    double s1, s2, c, sn;
    computePrincipalStress_PlaneStress(effStress, s1, s2, c, sn);
    auto invs = computeInvariants_PlaneStress(s1, s2);

    // Trial stress of the step, recovered from the strain and from the plastic
    // strain at the beginning of the step.
    const auto &strain6 = status->giveTempReducedStrain();
    const auto &plasticStrainOld = status->givePlasticStrain();
    const FloatArrayF< 3 >elasticTrial = {
        strain6[0] - plasticStrainOld[0],
        strain6[1] - plasticStrainOld[1],
        strain6[5] - plasticStrainOld[5]
    };
    auto sigTr = dot(givePlaneStressElasticStiffness(), elasticTrial);
    double s1Tr, s2Tr, cTr, snTr;
    computePrincipalStress_PlaneStress(sigTr, s1Tr, s2Tr, cTr, snTr);

    // W: first two columns of the inverse Jacobi matrix of the converged
    // return. Rows 1 and 2 form M, row 3 holds the sensitivity of the
    // hardening variable and row 4 that of the plastic multiplier. For an
    // elastic step the stresses follow the trial values and the other two
    // unknowns do not respond.
    FloatMatrixF< 4, 2 >W;
    if ( deltaLambda > 0. ) {
        auto J = computeJacobian_PlaneStress(invs, kappa, deltaLambda);
        auto Jinv = inv(J);
        for ( int i = 1; i <= 4; i++ ) {
            for ( int j = 1; j <= 2; j++ ) {
                W.at(i, j) = Jinv.at(i, j);
            }
        }
    } else {
        W.at(1, 1) = 1.;
        W.at(2, 2) = 1.;
    }

    // Auxiliary derivatives, all taken with respect to
    // z = (sigmaBar_1, sigmaBar_2, kappa_p, deltaLambda).
    auto dEpsTilde = computeDEquivStrainDZ_PlaneStress(invs);
    auto dAlphaC = computeDAlphaCDZ_PlaneStress(s1, s2);
    auto dXs = computeDDuctilityDamageDZ_PlaneStress(invs);
    const double xs = computeDuctilityMeasureDamage(gp, invs.sig, invs.rho);
    const double gamma = computeGamma_PlaneStress(invs, kappa);
    auto dGamma = computeDGammaDZ_PlaneStress(invs, kappa);

    FloatArrayF< 4 >dNorm;
    for ( int i = 0; i < 3; i++ ) {
        dNorm[i] = deltaLambda * dGamma[i];
    }
    dNorm[3] = gamma;

    const auto deltaPlasticStrain = status->giveTempPlasticStrain() - status->givePlasticStrain();
    const double rawNorm = computeStrainNorm(deltaPlasticStrain);

    const double alphaC = status->giveTempAlpha();
    const double betaC = computeBetaC_PlaneStress(invs, kappa);
    auto dBetaC = computeDBetaCDZ_PlaneStress(invs, kappa);

    // Tension: the history variables are frozen unless the damage loading
    // function was satisfied and the damage variable actually grew.
    FloatArrayF< 4 >dOmegaT;
    const double kappaDTOld = status->giveKappaDTension();
    const double kappaDT = status->giveTempKappaDTension();
    const double omegaT = status->giveTempDamageTension();
    if ( kappaDT > kappaDTOld && omegaT > status->giveDamageTension() && xs > 0. ) {
        auto dKappaDT = dEpsTilde * ( 1. / rateFactor );
        const double psiT = computePsiDamage(kappaDT, kappaDTOld);
        auto dPsiT = computeDPsiDamageDZ(kappaDT, kappaDTOld, dKappaDT);

        FloatArrayF< 4 >dK1, dK2;
        for ( int i = 0; i < 4; i++ ) {
            dK1[i] = ( rawNorm * dPsiT[i] + psiT * dNorm[i] ) / ( xs * rateFactor )
                     - psiT * rawNorm / ( xs * xs * rateFactor ) * dXs[i];
            dK2[i] = dKappaDT[i] / xs - ( kappaDT - kappaDTOld ) / ( xs * xs ) * dXs[i];
        }
        dOmegaT = computeDOmegaTensionDZ(kappaDT, status->giveTempKappaDTensionOne(),
                                        status->giveTempKappaDTensionTwo(), status->giveLe(),
                                        omegaT, rateFactor, dKappaDT, dK1, dK2);
    }

    // Compression.
    FloatArrayF< 4 >dOmegaC;
    const double kappaDCOld = status->giveKappaDCompression();
    const double kappaDC = status->giveTempKappaDCompression();
    const double omegaC = status->giveTempDamageCompression();
    if ( kappaDC > kappaDCOld && omegaC > status->giveDamageCompression() && xs > 0. ) {
        const double deltaEquiv = status->giveTempEquivStrain() - status->giveEquivStrain();
        FloatArrayF< 4 >dKappaDC;
        for ( int i = 0; i < 4; i++ ) {
            dKappaDC[i] = ( alphaC * dEpsTilde[i] + deltaEquiv * dAlphaC[i] ) / rateFactor;
        }
        const double psiC = computePsiDamage(kappaDC, kappaDCOld);
        auto dPsiC = computeDPsiDamageDZ(kappaDC, kappaDCOld, dKappaDC);

        FloatArrayF< 4 >dK1, dK2;
        for ( int i = 0; i < 4; i++ ) {
            double dProduct = alphaC * betaC * rawNorm * dPsiC[i]
                              + psiC * ( betaC * rawNorm * dAlphaC[i]
                                         + alphaC * rawNorm * dBetaC[i]
                                         + alphaC * betaC * dNorm[i] );
            dK1[i] = dProduct / ( xs * rateFactor )
                     - psiC * alphaC * betaC * rawNorm / ( xs * xs * rateFactor ) * dXs[i];
            dK2[i] = dKappaDC[i] / xs - ( kappaDC - kappaDCOld ) / ( xs * xs ) * dXs[i];
        }
        dOmegaC = computeDOmegaCompressionDZ(kappaDC, status->giveTempKappaDCompressionOne(),
                                            status->giveTempKappaDCompressionTwo(),
                                            omegaC, rateFactor, dKappaDC, dK1, dK2);
    }

    // N_d combines the reduction of the principal stresses by the current
    // damage with the sensitivity of the damage variables themselves.
    // damflag 3 applies omega_t to the whole effective stress, so both
    // principal stresses carry it whatever their sign; damflag 1 picks the
    // damage variable that belongs to the sign of each of them.
    const bool isotropicDamage = ( damageFlag == 3 );
    const bool tension1 = isotropicDamage || s1 >= 0.;
    const bool tension2 = isotropicDamage || s2 >= 0.;

    const double w1 = min(( tension1 ? omegaT : omegaC ), 0.999999);
    const double w2 = min(( tension2 ? omegaT : omegaC ), 0.999999);
    const auto &dw1 = ( tension1 ? dOmegaT : dOmegaC );
    const auto &dw2 = ( tension2 ? dOmegaT : dOmegaC );

    FloatMatrixF< 2, 4 >Nd;
    Nd.at(1, 1) = 1. - w1;
    Nd.at(2, 2) = 1. - w2;
    for ( int j = 1; j <= 4; j++ ) {
        Nd.at(1, j) -= s1 * dw1[j - 1];
        Nd.at(2, j) -= s2 * dw2[j - 1];
    }

    auto NdW = dot(Nd, W);

    const double n1 = ( 1. - w1 ) * s1;
    const double n2 = ( 1. - w2 ) * s2;
    double etaD;
    if ( fabs(s1Tr - s2Tr) > 1.e-12 * ( fabs(s1Tr) + fabs(s2Tr) ) ) {
        etaD = ( n1 - n2 ) / ( s1Tr - s2Tr );
    } else {
        // Coincident trial principal stresses: the limit of the factor is the
        // difference of the entries in the first row of Nd W.
        etaD = NdW.at(1, 1) - NdW.at(1, 2);
    }

    auto basis = computePlaneStressBasis(c, sn);
    answer = dot(dot(basis.A, dot(NdW, basis.B) ) + dyad(basis.aPhi, basis.mVec) * etaD,
                 givePlaneStressElasticStiffness() );
    return true;
}


FloatMatrixF< 3, 3 >
ConcreteDPM2::givePlaneStressFrozenDamageTangent(GaussPoint *gp, const FloatMatrixF< 3, 3 > &dEffective) const
{
    // damflag 0: the nominal stress is the effective stress, so there is no
    // damage term to freeze and the effective tangent is already the answer.
    if ( damageFlag == 0 ) {
        return dEffective;
    }

    // damflag 3: sigma = sigma_eff * (1 - omega_t), so with omega_t frozen the
    // nominal tangent is an exact scalar multiple of the effective one. The
    // damage is capped slightly below one to keep the matrix regular.
    if ( damageFlag == 3 ) {
        auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );
        auto D = dEffective;
        D *= 1. - min(status->giveTempDamageTension(), 0.999999);
        return D;
    }

    // damflag 1 builds the nominal stress from the tension and compression
    // parts of the effective stress, so its frozen-damage tangent is
    // P_omega * dEffective, with P_omega differentiating the split as well.
    // Only the current damage variables enter, which is what allows this term
    // to be formed from an effective tangent obtained by the subincrement
    // recursion (see the hand-off note, end of the damage-stiffness section).
    if ( damageFlag == 1 ) {
        auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );
        double omegaTension = min(status->giveTempDamageTension(), 0.999999);
        double omegaCompression = min(status->giveTempDamageCompression(), 0.999999);
        // In-plane components of the Voigt form written by embedPlaneStress.
        // No rate factor is involved: the plane-stress driver stores the
        // unscaled effective stress.
        const auto &eff6 = status->giveTempEffectiveStress();
        const FloatArrayF< 3 >effStress = { eff6[0], eff6[1], eff6[5] };
        return dot(this->computeDNominalDEffective_PlaneStress(effStress, omegaTension, omegaCompression), dEffective);
    }

    // damflag 2 reduces the effective stress by a scalar factor that depends
    // on alpha_c, which is itself a function of the principal stresses, so its
    // frozen-damage tangent needs d alpha_c / d sigma_eff in addition. That
    // derivative is not implemented yet.
    OOFEM_ERROR("psstiff 2 is available for damflag 0, 1 and 3; damflag 2 also needs the "
                "derivative of alpha_c with respect to the effective stress, "
                "which is not implemented yet");
}


FloatMatrixF< 3, 3 >
ConcreteDPM2::givePlaneStressStiffMtrx(MatResponseMode mode, GaussPoint *gp, TimeStep *tStep) const
{
    if ( oldPlaneStressFlag ) {
        // Companion to the legacy giveRealStressVector_PlaneStress branch above:
        // static condensation of the full 3d tangent/secant matrix.
        return StructuralMaterial::givePlaneStressStiffMtrx(mode, gp, tStep);
    }

    auto D = givePlaneStressElasticStiffness();

    if ( mode == ElasticStiffness ) {
        return D;
    }

    auto status = static_cast< ConcreteDPM2Status * >( giveStatus(gp) );

    // An integration point marked for deletion transfers zero stress whatever
    // the strain, so both the derivative and the secant of its response are
    // zero. Earlier versions returned the elastic matrix here, on the grounds
    // that a vanishing contribution might singularize the global matrix. That
    // made the stiffness inconsistent with the internal forces: the point
    // contributed nothing to the residual but still resisted deformation in
    // the matrix, so the global iteration was no longer differentiating its
    // own residual. A node loses all stiffness only if every element around it
    // has died, which is a genuine mechanism and better reported by the solver
    // than hidden behind a fictitious stiffness. The initial elastic matrix,
    // requested through ElasticStiffness above, is deliberately left intact.
    if ( status->giveTempDeletionFlag() ) {
        return FloatMatrixF< 3, 3 >();
    }

    // TangentStiffness: psstiff selects which matrix is delivered, from the
    // plastic-return tangent alone up to the fully consistent one. This says
    // nothing about how often the caller asks: the update frequency belongs to
    // the engineering model (stiffmode) and the solver (manrmsteps). An
    // analysis wanting the elastic matrix or the damaged secant asks for those
    // through stiffmode 2 and 1, which never reach this branch.
    if ( mode == TangentStiffness ) {
        // numtangent replaces the analytical matrix by central differences of
        // the stress evaluation, as it does for the 3d and 1d paths. It is
        // meant for checking the analytical tangent, not for production.
        if ( this->numTangent ) {
            return this->computePlaneStressNumericalTangent(gp, tStep);
        }

        // Derivative of the effective stress: the algorithmic tangent of the
        // plastic return, stored in the status by the last stress evaluation
        // (see performPlasticityReturn_PlaneStress and the hand-off note,
        // "Algorithmic stiffness matrix for plane stress"). The elastic matrix
        // stands in where no tangent has been stored yet, which happens before
        // the first stress evaluation, e.g. right after a restart.
        if ( status->hasPlaneStressTangent() ) {
            D = status->givePlaneStressTangent();
        }

        if ( psStiffFlag == 1 ) {
            return symmetrizeIfRequested_PlaneStress(D);
        }

        if ( psStiffFlag == 2 ) {
            return symmetrizeIfRequested_PlaneStress(this->givePlaneStressFrozenDamageTangent(gp, D) );
        }

        if ( psStiffFlag == 0 ) {
            // The fully consistent tangent, where the formula applies. It does
            // not cover a subdivided strain increment or a damflag other
            // than 1, and in those cases the frozen-damage tangent, which
            // stays valid, is returned instead.
            // The consistent tangent is not unique where the stress evaluation
            // switches regime, and the global iteration can then oscillate
            // between the two sides instead of converging. The remedy is left
            // to the solver, which shortens the step; only if psstiffmaxit is
            // given does the material itself give up after that many requests
            // in one step and offer the frozen-damage tangent instead, which is
            // continuous and positive definite.
            bool giveUp = false;
            if ( this->psStiffMaxIter > 0 ) {
                giveUp = status->noteTangentRequest(tStep->giveNumber() ) > this->psStiffMaxIter;
            }

            FloatMatrixF< 3, 3 >consistent;
            if ( !giveUp && this->computePlaneStressConsistentTangent(gp, D, consistent) ) {
                return symmetrizeIfRequested_PlaneStress(consistent);
            }
            return symmetrizeIfRequested_PlaneStress(this->givePlaneStressFrozenDamageTangent(gp, D) );
        }

        OOFEM_ERROR("unexpected psstiff value %d", psStiffFlag);
    }

    // SecantStiffness: the elastic matrix mapped through the damage reduction,
    // P_omega * De, which is what the algorithmic stiffness reduces to for
    // elastic unloading (see the hand-off note, damage-stiffness section). For
    // damflag 3 this is the elastic matrix times (1 - omega_t) and for
    // damflag 0 it is the elastic matrix itself, as before; for damflag 1 the
    // tension/compression split makes it a genuine matrix rather than a scalar
    // multiple, which is why it cannot be obtained by scaling.
    double omegaTension = min(status->giveTempDamageTension(), 0.999999);
    double omegaCompression = min(status->giveTempDamageCompression(), 0.999999);

    if ( damageFlag == 2 ) {
        // Still the scalar factor of the stress formula: the exact secant
        // would also involve the derivative of alpha_c, as for psstiff 2.
        double alpha = status->giveTempAlpha();
        D *= ( 1. - ( 1. - alpha ) * omegaTension ) * ( 1. - alpha * omegaCompression );
        return symmetrizeIfRequested_PlaneStress(D);
    }

    // In-plane components of the Voigt form written by embedPlaneStress.
    const auto &eff6 = status->giveTempEffectiveStress();
    const FloatArrayF< 3 >effStress = { eff6[0], eff6[1], eff6[5] };

    return symmetrizeIfRequested_PlaneStress(dot(this->computeDNominalDEffective_PlaneStress(effStress, omegaTension, omegaCompression), D) );
}

int
ConcreteDPM2::giveIPValue(FloatArray &answer,
                          GaussPoint *gp,
                          InternalStateType type,
                          TimeStep *tStep)
{
    auto status = static_cast< ConcreteDPM2Status * >( this->giveStatus(gp) );

    switch ( type ) {
    case IST_PlasticStrainTensor:
        answer = status->givePlasticStrain();
        return 1;

    case IST_DamageTensor:
        answer.resize(6);
        answer.zero();
        answer.at(1) = status->giveDamageTension();
        answer.at(2) = status->giveDamageCompression();
        answer.at(3) = status->giveDissWork();
        return 1;

#ifdef keep_track_of_dissipated_energy
    case IST_StressWorkDensity:
        answer.resize(1);
        answer.at(1) = status->giveStressWork();
        return 1;

    case IST_DissWorkDensity:
        answer.resize(1);
        answer.at(1) = status->giveDissWork();
        return 1;

    case IST_FreeEnergyDensity:
        answer.resize(1);
        answer.at(1) = status->giveStressWork() - status->giveDissWork();
        return 1;

#endif
    default:
        return StructuralMaterial::giveIPValue(answer, gp, type, tStep);
    }
}

std::unique_ptr<MaterialStatus> 
ConcreteDPM2::CreateStatus(GaussPoint *gp) const
{
    return std::make_unique<ConcreteDPM2Status>(gp);
}
} //end of namespace
