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

/*
 * The original idea for this class comes from
 * Dubois-Pelerin, Y.: "Object-Oriented  Finite Elements: Programming concepts and Implementation",
 * PhD Thesis, EPFL, Lausanne, 1992.
 */

#include "timestepcontroller.h"
#include "datastream.h"
#include "contextioerr.h"
#include "error.h"
#include "classfactory.h"
#include "engngm.h"
#include "function.h"
#include <algorithm>

namespace oofem {


void
TimeStepController :: initializeFrom(const std::shared_ptr<InputRecord> &ir)
{

  numberOfMetaSteps = ir->giveReader()->giveGroupRecords(ir,_IFT_EngngModel_nmsteps,DataReader::IR_mstepRec,/*optional*/true).size();
  IR_GIVE_OPTIONAL_FIELD(ir, this->alpha, _IFT_TimeStepController_alpha);

}


void
TimeStepController :: saveContext(DataStream &stream)
{

}


void
TimeStepController :: restoreContext(DataStream &stream)
{

}

void
TimeStepController :: restoreStepState(TimeStep &current, TimeStep &previous)
{
    currentStep = std::make_unique<TimeStep>(current);
    previousStep = std::make_unique<TimeStep>(previous);
    currentMetaStepNumber = std::max(0, current.giveMetaStepNumber() - 1);
}

 
TimeStep*
TimeStepController :: giveNextStep()
{
    int istep = eModel->giveNumberOfFirstStep();
    double totalTime = 1.;
    StateCounterType counter = 1;
    double dt = this->giveDeltaT();
    if ( !currentStep ) {
      currentStep = std::make_unique<TimeStep>(giveNumberOfTimeStepWhenIcApply(), eModel, 1, 0., dt, 0);
	    //currentStep = std::make_unique<TimeStep>(giveNumberOfTimeStepWhenIcApply(), eModel, 0, -dt, dt, 0);
    }

    auto mStepNum = currentStep->giveMetaStepNumber();
    previousStep = std :: move(currentStep);    
    istep =  previousStep->giveNumber() + 1;
    dt = this->giveCurrentMetaStep()->giveDeltaT(istep, previousStep);
    totalTime = previousStep->giveTargetTime() +  dt;
        
    counter = previousStep->giveSolutionStateCounter() + 1;

    //
    currentStep = std::make_unique<TimeStep>(istep, eModel, mStepNum, totalTime, dt, counter);
    //
    double intrinsicTime = previousStep->giveTargetTime() + this->alpha * dt;
    currentStep->setIntrinsicTime(intrinsicTime);
   
    return currentStep.get();
}


int
TimeStepController :: instanciateMetaSteps(DataReader &dr)
{
    int totalNumberOfSteps=0;
    // create meta steps
    metaStepList.clear();
    metaStepList.reserve(this->numberOfMetaSteps);
    for ( int i = 1; i <= this->numberOfMetaSteps; i++ ) {
        //MetaStep *mstep = new MetaStep(i, this);
        metaStepList.emplace_back(i, eModel);
    }

    // read problem domains
    auto mrecs=dr.giveGroupRecords(DataReader::IR_mstepRec,this->numberOfMetaSteps);
    int i=0;
    for(const std::shared_ptr<InputRecord>& mrec: mrecs){
        metaStepList[i].initializeFrom(mrec);
        totalNumberOfSteps += metaStepList[i].giveNumberOfSteps();
        i++;
    }
    return 1;
}


int
TimeStepController :: giveMetaStepNumber (double time, double tolerance) {
  for (int i=1; i<=this->numberOfMetaSteps; i++ ) {
    if (time < this->giveMetaStep(i)->giveFinalTime() - tolerance) {
      return i;
    }
  }
  if (time <= this->giveFinalTime() + tolerance) {
    return this->numberOfMetaSteps + 1;
  }
  OOFEM_ERROR("time beyond the final simulation time");
}



  
MetaStep *
TimeStepController :: giveMetaStep(int i)
{
    if ( ( i > 0 ) && ( i <= this->numberOfMetaSteps ) ) {
        return &this->metaStepList[i-1];
    } else {
        OOFEM_ERROR("undefined metaStep (%d)", i);
    }

    return NULL;
}


int
TimeStepController :: instanciateDefaultMetaStep(const std::shared_ptr<InputRecord> &ir)
{

  metaStepList.clear();
  this->numberOfMetaSteps = 1;
  metaStepList.reserve(1);
  //
  metaStepList.emplace_back(1, eModel);
  metaStepList[0].initializeFrom(ir);
  return 1;
}


void
TimeStepController :: initMetaStepAttributes(MetaStep *mStep)
{
    // update attributes
    eModel->updateAttributes(mStep); // virtual function
}
  




void
TimeStepController :: postInitialize()
{
    int istep = eModel->giveNumberOfFirstStep(true);
    int i=0;
    for ( auto &metaStep: metaStepList ) {
        istep = metaStep.setStepBounds(istep);
        if(i > 0) {
          metaStepList[i].setPreviousMetaStepFinalTime(metaStepList[i-1].giveFinalTime());
        }
        metaStepList[i].postInitialize();
        i++;
    }


}

void
TimeStepController :: reduceTimeStep()
{
  MetaStep *mS = this->giveCurrentMetaStep();
  mS->reduceTimeStep();
  this->currentStep->setTargetTime(this->currentStep->giveTargetTime()-this->currentStep->giveTimeIncrement()+mS->giveDeltaT());
  this->currentStep->setIntrinsicTime(this->currentStep->giveIntrinsicTime()-this->currentStep->giveTimeIncrement()+mS->giveDeltaT());
  this->currentStep->setTimeIncrement(mS->giveDeltaT());
  
}

void
TimeStepController :: adaptTimeStep(int nIter)
{
  
  MetaStep *mS = this->giveCurrentMetaStep();
  this->giveCurrentMetaStep()->adaptTimeStep(nIter, this->currentStep->giveTargetTime());
  this->currentStep->setTimeIncrement(mS->giveDeltaT());
  
}




  
  
} // end namespace oofem
