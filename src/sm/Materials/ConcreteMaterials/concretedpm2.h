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

#ifndef ConcreteDPM2_h
#define ConcreteDPM2_h

#include "sm/Materials/structuralmaterial.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "cltypes.h"
#include "sm/Materials/structuralms.h"
#include "sm/Materials/isolinearelasticmaterial.h"
#include "gausspoint.h"
#include "mathfem.h"

#define CDPM2_TOL 1.e-6
#define keep_track_of_dissipated_energy
///@name Input fields for ConcreteDPM2
//@{
#define _IFT_ConcreteDPM2_Name "con2dpm"
#define _IFT_ConcreteDPM2_fc "fc"
#define _IFT_ConcreteDPM2_ft "ft"
#define _IFT_ConcreteDPM2_ecc "ecc"
#define _IFT_ConcreteDPM2_kinit "kinit"
#define _IFT_ConcreteDPM2_ahard "ahard"
#define _IFT_ConcreteDPM2_bhard "bhard"
#define _IFT_ConcreteDPM2_chard "chard"
#define _IFT_ConcreteDPM2_dhard "dhard"
#define _IFT_ConcreteDPM2_dilation "dilation"
#define _IFT_ConcreteDPM2_asoft "asoft"
#define _IFT_ConcreteDPM2_bsoft "bsoft"
#define _IFT_ConcreteDPM2_hp "hp"
#define _IFT_ConcreteDPM2_yieldtol "yieldtol"
#define _IFT_ConcreteDPM2_newtoniter "newtoniter"
#define _IFT_ConcreteDPM2_wf "wf"
#define _IFT_ConcreteDPM2_efc "efc"
#define _IFT_ConcreteDPM2_softeningType "stype"
#define _IFT_ConcreteDPM2_ftOne "ft1"
#define _IFT_ConcreteDPM2_wfOne "wf1"
#define _IFT_ConcreteDPM2_strengthratetype "sratetype"
#define _IFT_ConcreteDPM2_energyratetype "eratetype"
#define _IFT_ConcreteDPM2_energyrateexponent "erateexp"
#define _IFT_ConcreteDPM2_deltatime "deltat"
#define _IFT_ConcreteDPM2_helem "helem"
#define _IFT_ConcreteDPM2_damflag "damflag"
#define _IFT_ConcreteDPM2_symtangent "symtangent"
#define _IFT_ConcreteDPM2_numtangent "numtangent"
#define _IFT_ConcreteDPM2_numtangentpert "numtangentpert"
#define _IFT_ConcreteDPM2_oldps "oldps"
#define _IFT_ConcreteDPM2_psreturn "psreturn"
#define _IFT_ConcreteDPM2_pssubcontrol "pssubcontrol"
#define _IFT_ConcreteDPM2_psstats "psstats"
#define _IFT_ConcreteDPM2_pstangentlevel "pstangentlevel"
//@}

namespace oofem {
/**
 * This class implements the material status associated to ConcreteDPM2.
 * Main article is "CDPM2: A damage-plasticity approach to modelling the failure of concrete"
 * International Journal of Solids and Structures, Volume 50, Issue 24, November 2013, Pages 3805-3816
 * See also https://petergrassl.com/Research/Constitutive/index.html for more info.
 * @author Peter Grassl, Dimitrios Xenos
 */
class ConcreteDPM2Status : public StructuralMaterialStatus
{
public:
    /// Values of history variable state_flag.
    enum state_flag_values {
        ConcreteDPM2_Elastic,
        ConcreteDPM2_Unloading,
        ConcreteDPM2_Plastic,
        ConcreteDPM2_Damage,
        ConcreteDPM2_PlasticDamage,
        ConcreteDPM2_VertexCompression,
        ConcreteDPM2_VertexTension,
        ConcreteDPM2_VertexCompressionDamage,
        ConcreteDPM2_VertexTensionDamage
    };



protected:

    /// @name History variables of the plasticity model
    //@{
    FloatArrayF< 6 >plasticStrain;
    FloatArrayF< 6 >tempPlasticStrain;

    FloatArrayF< 6 >reducedStrain;
    FloatArrayF< 6 >tempReducedStrain;

    FloatArrayF< 6 >effectiveStress;
    FloatArrayF< 6 >tempEffectiveStress;
    //@}

    /// @name Hardening variable
    //@{
    double kappaP = 0.;
    double tempKappaP = 0.;
    //@}

    double kappaPPeak = 0.;

    double deltaLambda = 0.;

    double le = 0.;

    /// Element deletion flags: the element is marked for deletion when the plastic return fails.
    int deletionFlag = 0;
    int tempDeletionFlag = 1;

    /**
     * Strain-subdivision depth of the stress return at this point (plane stress, 3d and 1d).
     *
     * Deliberately NOT a temp/committed pair: it has to survive from one
     * global equilibrium iteration to the next *within* a time step, and
     * initTempStatus() runs at every one of those. It is cleared instead in
     * updateYourself(), i.e. once the step has converged.
     *
     * Without it, every global iteration re-derives the depth from zero, so
     * the depth at a given Gauss point can change between iterations. Since
     * subdivision is path dependent, that makes the returned stress a
     * discontinuous function of the input strain and can stall the global
     * Newton iteration. See ConcreteDPM2::psSubControlFlag.
     *
     * Being part of the status it is private to one integration point, so the
     * subdivision control needs no synchronisation in a shared-memory
     * parallel build; only the aggregate statistics on the material do (see
     * ConcreteDPM2::psStatsReturnCalls).
     */
    int subdivisionDepth = 0;

    /// Subdivision depth at the start of the last plastic return (3D and 1D).
    int startDepth = 0;

    /**
     * Algorithmic (consistent) tangent of the dedicated plane-stress plastic
     * stress return, d(effective stress)/d(strain), stored by
     * ConcreteDPM2::performPlasticityReturn_PlaneStress at every stress
     * evaluation and read back by ConcreteDPM2::givePlaneStressStiffMtrx for
     * TangentStiffness requests. The influence of damage is deliberately not
     * taken into account.
     *
     * Like subdivisionDepth, deliberately NOT a temp/committed pair: the
     * stiffness wanted by a global iteration is the linearization of the most
     * recent stress evaluation, which initTempStatus must not wipe and which
     * never needs to be committed. It is not serialized either; after a
     * restart the flag below is false and the stiffness falls back to the
     * elastic estimate until the first stress evaluation stores a fresh
     * linearization.
     */
    FloatMatrixF< 3, 3 >planeStressTangent;
    /// Whether planeStressTangent has been stored since this status was created.
    bool planeStressTangentValid = false;

    double alpha = 0.;
    double tempAlpha = 0.;

    double equivStrain = 0.;
    double tempEquivStrain = 0.;

    double equivStrainTension = 0.;
    double tempEquivStrainTension = 0.;

    double equivStrainCompression = 0.;
    double tempEquivStrainCompression = 0.;

    double kappaDTension = 0.;
    double tempKappaDTension = 0.;

    double kappaDCompression = 0.;
    double tempKappaDCompression = 0.;

    double kappaDTensionOne = 0.;
    double tempKappaDTensionOne = 0.;

    double kappaDCompressionOne = 0.;
    double tempKappaDCompressionOne = 0.;

    double kappaDTensionTwo = 0.;
    double tempKappaDTensionTwo = 0.;

    double kappaDCompressionTwo = 0.;
    double tempKappaDCompressionTwo = 0.;

    double damageTension = 0.;
    double tempDamageTension = 0.;

    double damageCompression = 0.;
    double tempDamageCompression = 0.;

    double deltaEquivStrain = 0.;

    /// Rate factor of the current step, computed at the end of the previous step and kept constant once damage has started
    double rateFactor = 1.;
    double tempRateFactor = 0.;

    /// Rate factors in tension and compression, held during unloading
    double rateFactorTension = 1.;
    double tempRateFactorTension = 1.;
    double rateFactorCompression = 1.;
    double tempRateFactorCompression = 1.;

    /// Maximum and minimum principal strains that are used for calculation of strain rates
    double rateStrain = 0.;
    double tempRateStrain = 0.;
    double rateStrainCompression = 0.;
    double tempRateStrainCompression = 0.;

    /// Indicates the state (i.e. elastic, unloading, plastic, damage, vertex) of the Gauss point
    int state_flag = ConcreteDPM2Status::ConcreteDPM2_Elastic;
    int temp_state_flag = ConcreteDPM2Status::ConcreteDPM2_Elastic;


#ifdef keep_track_of_dissipated_energy
    /// Density of total work done by stresses on strain increments.
    double stressWork = 0.;
    /// Non-equilibrated density of total work done by stresses on strain increments.
    double tempStressWork = 0.;
    /// Density of dissipated work.
    double dissWork = 0.;
    /// Non-equilibrated density of dissipated work.
    double tempDissWork = 0.;
#endif

public:
    /// Constructor
    ConcreteDPM2Status(GaussPoint *gp);

    void initTempStatus() override;
    void updateYourself(TimeStep *tStep) override;
    void printOutputAt(FILE *file, TimeStep *tStep) const override;
    void saveContext(DataStream &stream, ContextMode mode) override;
    void restoreContext(DataStream &stream, ContextMode mode) override;
    const char *giveClassName() const override { return "ConcreteDPM2Status"; }


    // Inline functions for access to state variables

    /**
     * Get the reduced strain vector from the material status.
     * @return Strain vector.
     */
    const FloatArrayF< 6 > &giveReducedStrain() const { return reducedStrain; }

    /**
     * Get the reduced strain vector from the material status.
     * @return Strain vector.
     */
    const FloatArrayF< 6 > &giveTempReducedStrain() const { return tempReducedStrain; }


    /**
     * Get the effective stress vector from the material status.
     * @return effective stress vector.
     */
    const FloatArrayF< 6 > &giveTempEffectiveStress() const { return tempEffectiveStress; }

    /**
     * Get the plastic strain vector from the material status.
     * @return Strain vector.
     */
    const FloatArrayF< 6 > &givePlasticStrain() const { return plasticStrain; }

    /**
     * Get the deviatoric plastic strain norm from the material status.
     * @return DeviatoricPlasticStrainNorm.
     */
    double giveDeviatoricPlasticStrainNorm() const
    {
        auto dev = StructuralMaterial::computeDeviator(plasticStrain);
        return sqrt( .5 * ( 2. * dev [ 0 ] * dev [ 0 ] + 2. * dev [ 1 ] * dev [ 1 ] + 2. * dev [ 2 ] * dev [ 2 ] +
                            dev [ 3 ] * dev [ 3 ] + dev [ 4 ] * dev [ 4 ] + dev [ 5 ] * dev [ 5 ] ) );
    }

    /**
     * Get the volumetric plastic strain from the material status.
     * @return volumetricPlasticStrainNorm.
     */
    double giveVolumetricPlasticStrain() const
    {
        return 1. / 3. * ( plasticStrain [ 0 ] + plasticStrain [ 1 ] + plasticStrain [ 2 ] );
    }

    /**
     * Get the hardening variable of the plasticity model.
     * @return The hardening variable of the plasticity model.
     */
    double giveKappaP() const
    { return kappaP; }

    /// Element deletion flag accessors (element marked for deletion when the plastic return fails).
    void setTempDeletionFlag(int newFlag) { this->tempDeletionFlag = newFlag; }
    int giveDeletionFlag() const { return this->deletionFlag; }
    int giveTempDeletionFlag() const { return this->tempDeletionFlag; }

    /// Subdivision depth carried across global iterations within a time step.
    int giveSubdivisionDepth() const { return this->subdivisionDepth; }
    void setSubdivisionDepth(int d) { this->subdivisionDepth = d; }

    int giveStartDepth() const { return this->startDepth; }
    void setStartDepth(int d) { this->startDepth = d; }

    /// @name Algorithmic tangent of the last plane-stress stress evaluation (effective stress, damage not included).
    //@{
    bool hasPlaneStressTangent() const { return this->planeStressTangentValid; }
    const FloatMatrixF< 3, 3 > &givePlaneStressTangent() const { return this->planeStressTangent; }
    void letPlaneStressTangentBe(const FloatMatrixF< 3, 3 > &D)
    {
        this->planeStressTangent = D;
        this->planeStressTangentValid = true;
    }
    //@}

    /**
     * Get the hardening variable of the damage model from the
     * material status.
     * @return Hardening variable kappaD.
     */
    double giveKappaDTensionOne() const
    { return kappaDTensionOne; }

    /**
     * Get the compression hardening variable one of the damage model from the
     * material status.
     * @return Hardening variable kappaDCompressionOne.
     */
    double giveKappaDCompressionOne() const
    { return kappaDCompressionOne; }


    /**
     * Get the tension hardening variable two of the damage model from the
     * material status.
     * @return Hardening variable kappaDTensionTwo.
     */
    double giveKappaDTensionTwo() const
    { return kappaDTensionTwo; }


    /**
     * Get the compression hardening variable two of the damage model from the
     * material status.
     * @return Hardening variable kappaDCompressionTwo.
     */
    double giveKappaDCompressionTwo() const
    { return kappaDCompressionTwo; }


    /**
     * Get the equivalent strain from the
     * material status.
     * @return Equivalent strain equivStrain.
     */
    double giveEquivStrain() const
    { return equivStrain; }

    /**
     * Get the tension equivalent strain from the
     * material status.
     * @return Equivalent strain equivStrainTension.
     */
    double giveEquivStrainTension() const
    { return equivStrainTension; }


    /**
     * Get the compression equivalent strain from the
     * material status.
     * @return Equivalent strain equivStrainCompression.
     */
    double giveEquivStrainCompression() const
    { return equivStrainCompression; }

    /**
     * Get the tension damage variable of the damage model from the
     * material status.
     * @return Tension damage variable damageTension.
     */
    double giveDamageTension() const
    { return damageTension; }

    /**
     * Get the compressive damage variable of the damage model from the
     * material status.
     * @return Compressive damage variable damageCompression.
     */
    double giveDamageCompression() const
    { return damageCompression; }

    /**
     * Get the rate factor of the damage model from the
     * material status.
     * @return rate factor rateFactor.
     */
    double giveRateFactor() const
    { return rateFactor; }

    /**
     * Get the temp variable of the damage model from the
     * material status.
     * @return Damage variable damage.
     */
    double giveTempRateFactor() const
    { return tempRateFactor; }


    double giveRateStrain() const
    { return rateStrain; }

    void letTempRateStrainBe(double v)
    { tempRateStrain = v; }

    double giveRateStrainCompression() const
    { return rateStrainCompression; }

    void letTempRateStrainCompressionBe(double v)
    { tempRateStrainCompression = v; }

    double giveRateFactorTension() const
    { return rateFactorTension; }

    void letTempRateFactorTensionBe(double v)
    { tempRateFactorTension = v; }

    double giveRateFactorCompression() const
    { return rateFactorCompression; }

    void letTempRateFactorCompressionBe(double v)
    { tempRateFactorCompression = v; }


    void letTempAlphaBe(double v)
    { tempAlpha = v; }

    /**
     * Get the state flag from the material status.
     * @return State flag (i.e. elastic, unloading, yielding, vertex case yielding)
     */
    int giveStateFlag() const
    { return state_flag; }


    // giveTemp:

    // Functions used to access the temp variables.
    /**
     * Get the temp value of the full plastic strain vector from the material status.
     * @return Temp value of plastic strain vector.
     */
    const FloatArrayF< 6 > &giveTempPlasticStrain() const { return tempPlasticStrain; }

    /**
     *  Get the temp value of the volumetric plastic strain in plane stress
     */
    double giveTempVolumetricPlasticStrain() const
    { return 1. / 3. * ( tempPlasticStrain [ 0 ] + tempPlasticStrain [ 1 ] + tempPlasticStrain [ 2 ] ); }

    /**
     * Get the temp value of the hardening variable of the plasticity model
     * from the material status.
     * @return Temp value of hardening variable kappaP.
     */
    double giveTempKappaP() const
    { return tempKappaP; }

    double giveDeltaLambda() const
    { return deltaLambda; }

    /**
     * Get the temp value of the hardening variable of the damage model
     * from the material status.
     * @return Temp value of the damage variable damage.
     */
    double giveKappaDTension() const
    { return kappaDTension; }

    /**
     * Get value of alpha from the status.
     * @return value of alpha.
     */
    double giveAlpha() const
    { return alpha; }

    /**
     * Get value of temp alpha from the status.
     * @return value of temp alpha.
     */
    double giveTempAlpha() const
    { return tempAlpha; }



    /**
     * Get the temp value of the hardening variable of the damage model
     * from the material status.
     * @return Temp value of the damage variable damage.
     */
    double giveKappaDCompression() const
    { return kappaDCompression; }

    /**
     * Get the temp value of the hardening variable of the damage model
     * from the material status.
     * @return Temp value of the damage variable damage.
     */
    double giveTempDamageTension() const
    { return tempDamageTension; }

    /**
     * Get the temp value of the hardening variable of the damage model
     * from the material status.
     * @return Temp value of the damage variable damage.
     */
    double giveTempDamageCompression() const
    { return tempDamageCompression; }

    /**
     * Get the temp value of the hardening variable of the damage model
     * from the material status.
     * @return Temp value of the damage variable damage.
     */
    double giveDeltaEquivStrain() const
    { return deltaEquivStrain; }

    /**
     * Get the temp value of the state flag from the material status.
     * @return Temp value of the state flag (i.e. elastic, unloading,
     * yielding, vertex case yielding).
     */
    int giveTempStateFlag() const
    { return temp_state_flag; }

    // letTemp...be :
    // Functions used by the material to assign a new value to a temp variable.
    /**
     * Assign the temp value of deviatoric plastic strain.
     * @param v New temp value of deviatoric plastic strain
     */
    void letTempPlasticStrainBe(const FloatArrayF< 6 > &v)
    { tempPlasticStrain = v; }


    void letTempReducedStrainBe(const FloatArrayF< 6 > &v)
    { tempReducedStrain = v; }

    void letTempEffectiveStressBe(const FloatArrayF< 6 > &v)
    { tempEffectiveStress = v; }


    /**
     * Assign the temp value of the hardening variable of the plasticity model.
     * @param v New temp value of the hardening variable
     */
    void letTempKappaPBe(double v)
    { tempKappaP = v; }

    void letDeltaLambdaBe(double v)
    { deltaLambda = v; }

    /**
     * Assign the temp value of the rate factor of the damage model.
     * @param v New temp value of the damage variable
     */
    void letTempKappaDTensionBe(double v)
    { tempKappaDTension = v; }

    /**
     * Assign the temp value of the rate factor of the damage model.
     * @param v New temp value of the damage variable
     */
    void letTempKappaDCompressionBe(double v)
    { tempKappaDCompression = v; }

    /**
     * Assign the temp value of the hardening variable of the damage model.
     * @param v New temp value of the hardening variable
     */
    void letTempKappaDTensionOneBe(double v)
    { tempKappaDTensionOne = v; }

    /**
     * Assign the temp value of the hardening variable of the damage model.
     * @param v New temp value of the hardening variable
     */
    void letTempKappaDCompressionOneBe(double v)
    { tempKappaDCompressionOne = v; }

    /**
     * Assign the temp value of the second tension hardening variable of the damage model.
     * @param v New temp value of the second tension hardening variable
     */
    void letTempKappaDTensionTwoBe(double v)
    { tempKappaDTensionTwo = v; }

    /**
     * Assign the temp value of the second compression hardening variable of the damage model.
     * @param v New temp value of the second compression hardening variable
     */
    void letTempKappaDCompressionTwoBe(double v)
    { tempKappaDCompressionTwo = v; }

    /**
     * Assign the temp value of the tensile damage variable of the damage model.
     * @param v New temp value of the tensile damage variable
     */
    void letTempDamageTensionBe(double v)
    { tempDamageTension = v; }

    /**
     * Assign the temp value of the compressive damage variable of the damage model.
     * @param v New temp value of the compressive damage variable
     */
    void letTempDamageCompressionBe(double v)
    { tempDamageCompression = v; }

    /**
     * Assign the temp value of the rate factor of the damage model.
     * @param v New temp value of the damage variable
     */
    void letTempRateFactorBe(double v)
    { tempRateFactor = v; }

    /**
     * Assign the temp value of the rate factor of the damage model.
     * @param v New temp value of the damage variable
     */
    void letTempEquivStrainBe(double v)
    { tempEquivStrain = v; }

    /**
     * Assign the temp value of the rate factor of the damage model.
     * @param v New temp value of the damage variable
     */
    void letTempEquivStrainTensionBe(double v)
    { tempEquivStrainTension = v; }

    /**
     * Assign the temp value of the rate factor of the damage model.
     * @param v New temp value of the damage variable
     */
    void letTempEquivStrainCompressionBe(double v)
    { tempEquivStrainCompression = v; }

    /**
     *  Gives the characteristic length.
     */
    double giveLe() const { return le; }

    /**
     *  Sets the characteristic length.
     */
    void setLe(double ls)
    { le = ls; }
    /**
     * Assign the temp value of the state flag.
     * @param v New temp value of the state flag (i.e. elastic, unloading, yielding,
     * vertex case yielding).
     */
    void letTempStateFlagBe(const int v)
    { temp_state_flag = v; }

    void letKappaPPeakBe(double kappa)
    { kappaPPeak = kappa; }
#ifdef keep_track_of_dissipated_energy
    /// Returns the density of total work of stress on strain increments.
    double giveStressWork() { return stressWork; }
    /// Returns the temp density of total work of stress on strain increments.
    double giveTempStressWork() { return tempStressWork; }
    /// Sets the density of total work of stress on strain increments to given value.
    void setTempStressWork(double w) { tempStressWork = w; }
    /// Returns the density of dissipated work.
    double giveDissWork() { return dissWork; }
    /// Returns the density of temp dissipated work.
    double giveTempDissWork() { return tempDissWork; }
    /// Sets the density of dissipated work to given value.
    void setTempDissWork(double w) { tempDissWork = w; }
    /**
     * Computes the increment of total stress work and of dissipated work
     * (gf is the dissipation density per unit volume at complete failure,
     * it is needed only to determine which extremely small dissipation
     * can be set to zero to get clean results, but parameter gf can be
     * set to zero if not available).
     */
    void computeWork(GaussPoint *gp, double ft);
#endif
};


//   **************************************************
//   *** CLASS CONCRETE DAMAGE PLASTICITY MODEL 2   ***
//   **************************************************

/**
 * This class contains the combination of a local plasticity model for concrete with a local isotropic damage model.
 * This is an extension of concretedpm2. The yield surface of the plasticity model is based on the extension of the Menetrey and Willam yield criterion.
 * The flow rule is nonassociated. The evolution laws of the hardening variables depend on the stress state.
 * The plasticity model describes only hardening and perfect plasticity.
 * It is based on the effective stress. The damage parameter of the isotropic damage model is based on the total volumetric strain.
 * An exponential softening law is implemented.
 *
 * @author Peter Grassl, Dimitrios Xenos
 */
class OOFEM_EXPORT ConcreteDPM2 : public StructuralMaterial
{
public:

    enum ConcreteDPM2_ReturnResult {
        RR_Unknown,
        RR_NotConverged,
        RR_Converged
    };

    enum ConcreteDPM2_ReturnType {
        RT_Unknown,
        RT_Regular,
        RT_Tension,
        RT_Compression,
        RT_Auxiliary
    };

    /**
     * Haigh-Westergaard invariants of the in-plane principal effective stress
     * {s1, s2, 0} (s3 = 0, plane stress) and their derivatives with respect to
     * the two in-plane principal stresses. Used by the plane-stress stress
     * return algorithm only.
     */
    struct PlaneStressInvariants {
        double s1 = 0., s2 = 0., sig = 0., rho = 0., theta = 0.;
        FloatArrayF< 2 >dRho;        ///< d rho / d s_i
        FloatMatrixF< 2, 2 >ddRho;   ///< d2 rho / d s_i d s_j
        FloatArrayF< 2 >dTheta;      ///< d theta / d s_i  (sgn(0) = 0 convention)
    };

    /**
     * Consistent linearization of one converged plane-stress return (or of a
     * group of subincrements treated as one return): the sensitivities of the
     * final Cartesian stress and of the hardening variable to the trial
     * Cartesian stress and to the trial hardening variable,
     *
     *   delta sigma = T delta sigmaTr + t delta kappaTr
     *   delta kappa = n . delta sigmaTr + mu delta kappaTr
     *
     * For a single return over the whole strain increment, kappaTr is fixed
     * and the algorithmic stiffness is simply T De. With strain subdivision,
     * the four blocks feed the recursion that propagates d sigma / d eps and
     * d kappa / d eps through the subincrements (see
     * ConcreteDPM2::performPlasticityReturn_PlaneStress_Monotone).
     */
    struct PlaneStressLinearization {
        FloatMatrixF< 3, 3 >T;  ///< d sigma / d sigmaTr
        FloatArrayF< 3 >t;      ///< d sigma / d kappaTr
        FloatArrayF< 3 >n;      ///< d kappa / d sigmaTr
        double mu = 0.;         ///< d kappa / d kappaTr
    };


protected:
    /// Parameters of the yield surface of the plasticity model. fc is the uniaxial compressive strength, ft the uniaxial tensile strength and ecc controls the out of roundness of the deviatoric section.
    double fc = 0., ft = 0., ecc = 0.;

    /** Parameter which controls the type of damage that is used together with plasticity
     * 0: tensile and compression damage based on split of stress state
     */
    int damageFlag = 0;

    /// If true, the consistent tangent is symmetrised (0.5*(D+D^T)) so it works with symmetric solvers.
    bool symTangent = true;

    /// If true, the tangent is computed numerically (central difference of the full plastic+damage response).
    bool numTangent = false;

    /// Strain perturbation for the numerical tangent, relative to e0 = ft/E.
    double numTangentPert = 1.e-4;

    /** Selects the plane stress algorithm, for comparative studies.
     * 0: dedicated plane-stress return mapping (default).
     * 1: legacy generic approach, iterating the out-of-plane strain on top
     *    of the 3d return mapping (StructuralMaterial::giveRealStressVector_PlaneStress).
     */
    int oldPlaneStressFlag = 0;

    /**
     * Selects the Newton formulation inside the dedicated plane-stress return
     * mapping. Ignored when oldPlaneStressFlag != 0.
     *
     * Two independent mechanisms are available, which fix different things:
     *
     * - *reduced 3x3 branch*: when kappa_p < 1 but the trial stress already
     *   violates the fully hardened (kappa_p = 1) surface, hardening alone
     *   cannot resolve the violation and dF/dKappa is then typically positive,
     *   which makes the coupled 4x4 solve predict a spurious negative plastic
     *   multiplier. The branch freezes kappa_p, solves the reduced system in
     *   (sigma_1, sigma_2, deltaLambda) only, and then restores kappa_p
     *   consistently, capped at 1. It triggers wherever the trial stress lies
     *   outside the kappa_p = 1 surface, which includes compression.
     * - *clipped derivative*: dF/dKappa is set to zero whenever the formula
     *   returns a positive value, the convention the 3d algorithm already
     *   uses (computeDFDKappa rather than computeDFDKappa_NoCutoff). It
     *   triggers where the larger principal stress exceeds roughly ft, i.e.
     *   in tension.
     *
     * The triggers differ, so the mechanisms are complementary rather than
     * alternatives:
     *
     * 0 (default): both. Recommended.
     * 1: clipped derivative only.
     * 2: reduced 3x3 branch only. This is the behaviour released before
     *    these options were introduced.
     * 3: neither. Known to fail (it deletes elements on ordinary
     *    three-point-bending meshes); retained only for comparison.
     */
    int psReturnFlag = 0;

    /**
     * Controls the strain subdivision around the plane-stress return. When a
     * return fails the strain increment is halved and retried; the number of
     * halvings is the depth. The depth can shrink again in two independent
     * ways, and this flag selects which of them are suppressed:
     *
     * - *within a call*: after each successful subincrement the plain
     *   algorithm goes back to attempting the whole remaining increment, so
     *   the substep size grows again and only shrinks on the next failure.
     * - *across global iterations*: the depth is re-derived from zero at
     *   every global equilibrium iteration, because the return always starts
     *   from the last converged state.
     *
     * Subdivision is path dependent, so integrating one strain increment in
     * 2^n versus 2^(n+1) subincrements gives slightly different stresses. If n
     * is free to change between global iterations, the returned stress is a
     * discontinuous function of the strain, the global residual jumps, and
     * Newton can stall badly.
     *
     * 0 (default): both suppressed. The substep never grows during a call,
     *    and the depth reached is remembered per Gauss point
     *    (ConcreteDPM2Status::subdivisionDepth) and reused at the next global
     *    iteration of the same step. Recommended.
     * 1: only the within-call growth is suppressed; every global iteration
     *    still starts from the full increment. Measured to behave almost
     *    exactly like 2, so it is of interest only for further study.
     * 2: neither suppressed. This is the behaviour released before these
     *    options were introduced.
     */
    int psSubControlFlag = 0;

    /**
     * Emit one line of plane-stress local-return statistics per time step
     * (call counts, local Newton iterations, subdivision and depth changes).
     * Off by default: it is diagnostic output for algorithm studies, not
     * something an ordinary analysis needs. The underlying counters are not
     * synchronised, so the reported figures are only reliable in a
     * single-threaded build; computed results are unaffected either way.
     */
    int psStatsFlag = 0;

    /**
     * Consistency level of the plane-stress algorithmic tangent when the
     * strain increment had to be subdivided. The linearization is propagated
     * subincrement by subincrement (fully consistent) as long as the
     * subdivision level does not exceed this value; subincrements at deeper
     * levels are lumped into groups of size 2^-psTangentLevel and each group
     * is linearized as if it were a single return, which is cheaper but only
     * approximate. 10 (default) equals the deepest possible subdivision, so
     * the tangent is always fully consistent; 0 always linearizes the whole
     * strain increment as one return, evaluated at the final state with the
     * summed plastic multiplier. Without subdivision the value is irrelevant:
     * the single return is linearized exactly.
     */
    int psTangentLevel = 10;

    double e0 = 0.;

    /// Parameter of the ductilityMeasure of the plasticity model.
    double AHard = 0.;
    /// Parameter of the ductilityMeasure of the plasticity model.
    double BHard = 0.;
    /// Parameter of the ductilityMeasure of the plasticity model.
    double CHard = 0.;
    /// Parameter of the ductilityMeasure of the plasticity model.
    double DHard = 0.;

    /// Hardening modulus.
    double hardeningModulus = 0.;

    /// Parameter of the ductilityMeasure of the damage model.
    double ASoft = 0.;

    /// Parameter of the ductilityMeasure of the damage model.
    double BSoft = 0.;

    /// Parameter of the hardening law of the plasticity model.
    double yieldHardPrimePeak = 0.;

    /// Parameter of the hardening law of the plasticity model.
    double yieldHardInitial = 0.;

    /// Control parameter for te volumetric plastic flow of the plastic potential.
    double dilationConst = 0.;

    /// Friction parameter of the yield surface.
    double m = 0.;

    /// Dilation parameter of the plastic potential.
    double mQ = 0.;

    /// Element size (to be used in fracture energy approach (crack band).
    double helem = 0.;

    /// Pointer for linear elastic material.
    IsotropicLinearElasticMaterial linearElasticMaterial;

    /// Elastic Young's modulus.
    double eM = 0.;
    /// Elastic shear modulus.
    double gM = 0.;
    /// Elastic bulk modulus.
    double kM = 0.;
    /// Elastic poisson's ration.
    double nu = 0.;

    /// Control parameter for the exponential softening law.
    double efCompression = 0.;

    /// Control parameter for the linear/bilinear softening law in tension.
    double wf = 0.;

    /// Control parameter for the bilinear softening law in tension.
    double wfOne = 0.;

    /// Control parameter for the bilinear softening law.
    double ftOne = 0.;

    /// yield tolerance for the plasticity model.
    double yieldTol = 0.;

    /// yield tolerance for the damage model.
    double yieldTolDamage = 0.;

    /// Maximum number of iterations for stress return.
    int newtonIter = 0;

    /// Type of softening function used.
    int softeningType = 0;

    /// Input parameter which simulates a loading rate. Only for debugging purposes.
    double deltaTime = 0.;

    /** Type of strength strain rate dependence used.
     * 0 = no strain rate (default)
     * 1 = Model Code 2010 initial branch of strain rate effect for strength
     * 2 = Model Code 2010 initial and second branch of strain rate effect for strength
     */
    int strengthRateType = 0;

    /** Exponent n of the rate dependence of the fracture energy, used if strengthRateType > 0.
     * The fracture energy is increased by rateFactor^n, with 0 <= n <= 1.
     * n = 0 keeps the fracture energy constant (default), n = 1 increases it by the rate factor.
     */
    double energyRateExponent = 0.;

public:
    /// Constructor
    ConcreteDPM2(int n, Domain *d);

    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;

    const char *giveClassName() const override { return "ConcreteDPM2"; }
    const char *giveInputRecordName() const override { return _IFT_ConcreteDPM2_Name; }

    FloatArrayF< 6 >giveRealStressVector_3d(const FloatArrayF< 6 > &strain, GaussPoint *gp, TimeStep *tStep) const override;

    FloatArrayF< 1 >giveRealStressVector_1d(const FloatArrayF< 1 > &strain, GaussPoint *gp, TimeStep *tStep) const override;

    bool hasMaterialModeCapability(MaterialMode mode) const override;

    /**
     * Perform stress return of the plasticity model and compute history variables.
     * @param gp Gauss point.
     * @param D stiffness matrix
     * @param strain Strain vector of this Gauss point.
     */
    FloatArrayF< 6 >performPlasticityReturn(GaussPoint *gp,
                                            const FloatMatrixF< 6, 6 > &D,
                                            const FloatArrayF< 6 > &strain) const;

    /**
     * Check if the trial stress state falls within the vertex region of the plasticity model at the apex of triaxial extension or triaxial compression.
     * @returns true for vertex case and false if regular stress return can be used.
     * @param answer Volumetric apex stress.
     * @param sig Volumetric stress.
     * @param tempKappa Hardening variable.
     * @param gp Gauss point
     */
    void checkForVertexCase(double &answer,
                            ConcreteDPM2_ReturnType &returnType,
                            double sig,
                            double tempKappa,
                            GaussPoint *gp) const;

    /**
     * Perform regular stress return for the plasticity model, i.e. if the trial stress state does not lie in the vertex region.
     * @param stress Stress vector which is computed.
     * @param kappaP Initial guess for kappa P (i.e. previous kappa)
     * @param gp Gauss point.
     * @param theta Load angle of trial stress (remains constant throughout return).
     */
    double performRegularReturn(FloatArrayF< 6 > &stress,
                                ConcreteDPM2_ReturnResult &returnResult,
                                ConcreteDPM2_ReturnType &returnType,
                                double kappaP,
                                GaussPoint *gp,
                                double theta) const;

    /**
     * Compute jacobian for 2D(plane strain) and 3d cases
     * @param sig volumetric strain
     * @param rho deviatoric
     * @param tempKappa plastic strain
     * @param deltaLambda plastic multiplier
     * @param gp Gauss point
     */
    FloatMatrixF< 4, 4 >computeJacobian(double sig,
                                        double rho,
                                        double theta,
                                        double tempKappa,
                                        double deltaLambda,
                                        GaussPoint *gp) const;

    /**
     * Perform stress return for vertex case of the plasticity model, i.e. if the trial stress state lies within the vertex region.
     * @param stress Stress vector of this Gauss point.
     * @param apexStress Volumetric stress at the apex of the yield surface.
     * @param theta Lode angle.
     * @param tempKappaP temporary cummulative plastic strain
     * @param gp Gauss point.
     * @returns updated temporary cummulative plastic strain
     */
    double performVertexReturn(FloatArrayF< 6 > &stress,
                               ConcreteDPM2_ReturnResult &returnResult,
                               ConcreteDPM2_ReturnType &returnType,
                               double apexStress,
                               double tempKappaP,
                               GaussPoint *gp) const;

    /**
     * Compute the yield value based on stress and hardening variable.
     * @param sig Volumetric stress.
     * @param rho Length of the deviatoric stress.
     * @param theta Lode angle of the stress state.
     * @param tempKappa Hardening variable.
     * @returns Yield value.
     */
    double computeYieldValue(double sig,
                             double rho,
                             double theta,
                             double tempKappa) const;

    /**
     * Compute the value of the hardening function based on the hardening variable.
     * @param tempKappa Hardening variable.
     * @returns Value of the hardening function.
     */
    double computeHardeningOne(double tempKappa) const;

    /** Compute the derivative of the hardening function based on the
     *  hardening parameter.
     *  @param tempKappa Hardening variable.
     *  @return Derivative of the hardening function.
     */
    double computeHardeningOnePrime(double tempKappa) const;

    /**
     * Compute the value of the hardening function based on the hardening variable.
     * @param tempKappa Hardening variable.
     * @return Value of the hardening function.
     */
    double computeHardeningTwo(double tempKappa) const;

    /**
     * Compute the derivative of the hardening function based on the
     * hardening parameter.
     * @param tempKappa Hardening variable.
     * @return Derivative of the hardening function.
     */
    double computeHardeningTwoPrime(double tempKappa) const;

    /** Compute the derivative of the yield surface with respect to the hardening
     *  variable based on the stress state and the hardening variable
     *  @param sig Volumetric stress.
     *  @param rho Deviatoric length.
     *  @param theta Lode angle.
     *  @param tempKappa Hardening variable.
     *  @return Derivative of the yield surface.
     */
    double computeDFDKappa(double sig,
                           double rho,
                           double theta,
                           double tempKappa) const;

    /**
     * Compute the derivative of kappa with respect of delta lambda based on the stress state and the hardening variable.
     * @param sig Volumetric stress.
     * @param rho Length of the deviatoric stress.
     * @param theta Lode angle
     * @param tempKappa Hardening variable.
     * @return Derivative of kappa with respect to delta lambda.
     */
    double computeDKappaDDeltaLambda(double sig, double rho, double theta, double tempKappa) const;


    /**
     * Compute the ductility measure based on the stress state.
     * @param sig Volumetric stress.
     * @param rho Length of the deviatoric strength.
     * @param theta Lode angle of stress state.
     * @return Ductility measure.
     */
    virtual double computeDuctilityMeasure(double sig,
                                           double rho,
                                           double theta) const;

    /**
     * Compute derivative the ductility measure with respect to  the stress state.
     * @param answer array of the derivative of the ductility measure with respect to volumetric and deviatoric stress
     * @param sig Volumetric stress.
     * @param rho Length of the deviatoric strength.
     * @param theta Lode angle.
     * @param tempKappa plastic strain
     */
    FloatArrayF< 2 >computeDDuctilityMeasureDInv(double sig,
                                                 double rho,
                                                 double theta,
                                                 double tempKappa) const;

    /**
     * Compute derivative the palstic potential function with respect to  the stress state.
     * @param answer array of the derivative of the plastic potential with respect to volumetric and deviatoric stress
     * @param sig volumetric stress.
     * @param rho deviatoric stress.
     * @param tempKappa plastic strain
     */
    FloatArrayF< 2 >computeDGDInv(double sig,
                                  double rho,
                                  double tempKappa) const;

    /**
     * This function computes the ratio of the volumetric and deviatoric component
     * of the flow direction. It is used within the vertex return to check,
     * if the vertex return is admissible.
     */
    double computeRatioPotential(double sig,
                                 double rho,
                                 double tempKappa) const;

    /**
     * Computes the rate factor for the next step from the principal strain rates of the current step.
     * The rate factors in tension and compression are held during unloading, and the rate factor is
     * kept constant once damage has started.
     */
    void updateRateFactor(double alpha,
                          double deltaTime,
                          GaussPoint *gp) const;

    /// Rate factor of the current step, by which the strengths are scaled.
    double giveCurrentRateFactor(GaussPoint *gp) const;

    /**
     * Computes the second derivative of the plastic potential with respect to the
     * invariants sig and rho are computed.
     */
    FloatMatrixF< 2, 2 >computeDDGDDInv(double sig,
                                        double rho,
                                        double tempKappa) const;


    /**
     * Computes the second derivative of the plastic potential with respect to the
     * stress.
     */
    FloatMatrixF< 6, 6 >computeDDGDDStress(const FloatArrayF< 6 > &stress,
                                           const double tempKappa) const;


    /**
     * Computes the derivative of cos theta with respect to the
     * stress.
     */
    FloatArrayF< 6 >computeDCosThetaDStress(const FloatArrayF< 6 > &stress) const;

    /**
     * Computes the second derivative of cos theta with respect to the
     * stress.
     */
    FloatMatrixF< 6, 6 >computeDDCosThetaDDStress(const FloatArrayF< 6 > &stress) const;

    /**
     * The mixed derivative of the plastic potential with respect
     * to the invariants and the hardening parameter are determined.
     */
    FloatArrayF< 2 >computeDDGDInvDKappa(double sig,
                                         double rho,
                                         double tempKappa) const;


    /**
     * Computes the mixed derivative of the hardening parameter kappa with
     * respect to the plastic multiplier delta Lambda and the invariants sig
     * and rho.
     */
    FloatArrayF< 2 >computeDDKappaDDeltaLambdaDInv(double sig,
                                                   double rho,
                                                   double theta,
                                                   double tempKappa) const;

    /**
     * Computes the derivative of evolution law of hardening variable with respect to the
     * stress.
     */
    FloatArrayF< 6 >computeDDKappaDDeltaLambdaDStress(const FloatArrayF< 6 > &stress, double tempKappa) const;


    /**
     * Computes the second mixed derivative of plastic potential with respect to the
     * stress and kappa.
     */
    FloatArrayF< 6 >computeDDGDStressDKappa(const FloatArrayF< 6 > &stress, double tempKappa) const;

    /**
     * Computes the derivative of the evolution law of the hardening parameter kappa with respect to the hardening variable kappa.
     */
    double computeDDKappaDDeltaLambdaDKappa(double sig, double rho, double theta, double tempKappa) const;


    /**
     * Computes the derivative of the yield surface with respect to the
     * invariants sig and rho.
     */
    FloatArrayF< 2 >computeDFDInv(double sig,
                                  double rho,
                                  double theta,
                                  double tempKappa) const;

    /**
     * Computes the derivative of the yield surface with respect to the
     * stress.
     */
    FloatArrayF< 6 >computeDFDStress(const FloatArrayF< 6 > &stress,
                                     const double tempKappa) const;

    /**
     * Computes the derivative of the plastic potential with respect to the
     * stress.
     */
    FloatArrayF< 6 >computeDGDStress(const FloatArrayF< 6 > &stress,
                                     const double tempKappa) const;

    /**
     * Computes full Jacobian used for the algorithmic tangent stiffness
     */
    FloatMatrixF< 8, 8 >computeFullJacobian(const FloatArrayF< 6 > &stress,
                                            const double deltaLambda,
                                            GaussPoint *gp,
                                            TimeStep *atTime,
                                            const double tempKappa) const;

    /// Compute tempKappa.
    double computeTempKappa(double kappaInitial,
                            double sigTrial,
                            double rhoTrial,
                            double sig) const;

    /// Compute damage parameters
    FloatArrayF< 2 >computeDamage(const FloatArrayF< 6 > &strain, const FloatMatrixF< 6, 6 > &D, double timeFactor, GaussPoint *gp, TimeStep *tStep, double alpha, const FloatArrayF< 6 > &effectiveStress) const;


    /// Check for un- and reloading in the damage part
    int checkForUnAndReloading(double &tempEquivStrain,
                               double &minEquivStrain,
                               const FloatMatrixF< 6, 6 > &D,
                               GaussPoint *gp) const;

    /// Compute alpha for rate effect
    double computeAlpha(FloatArrayF< 6 > &effectiveStressTension, FloatArrayF< 6 > &effectiveStressCompression, const FloatArrayF< 6 > &effectiveStress) const;

    /// Compute damage parameter in tension.
    virtual double computeDamageParamTension(double equivStrain, double kappaOne, double kappaTwo, double le, double omegaOld, double rateFactor, GaussPoint *gp) const;

    /// Compute damage parameter in compression.
    virtual double computeDamageParamCompression(double equivStrain, double kappaOne, double kappaTwo, double omegaOld, double rateFactor) const;

    /// Compute equivalent strain value for tension.
    double computeDeltaPlasticStrainNormTension(double tempKappaD, double kappaD, GaussPoint *gp) const;

    /// Compute equivalent strain value for compression.
    double computeDeltaPlasticStrainNormCompression(double tempAlpha, double tempKappaD, double kappaD, GaussPoint *gp, const double rho) const;

    /// Compute the base equivalent strain value.
    virtual double computeEquivalentStrain(double sig, double rho, double theta) const;

    /// Compute the ductility measure for the damage model.
    double computeDuctilityMeasureDamage(GaussPoint *gp, const double sig, const double rho) const;

    /**
     * Initialize the characteristic length, if damage is not yet activated
     * Set the increase factor for the strain rate dependence
     */
    void initDamaged(double kappa,
                     const FloatArrayF< 6 > &strain,
                     GaussPoint *gp) const;

    /// Compute the Haigh-Westergaard coordinates.
    void computeCoordinates(const FloatArrayF< 6 > &stress, double &sig, double &rho, double &theta) const;


    /// Assign state flag.
    void assignStateFlag(GaussPoint *gp) const;

    /// Computes the derivative of rho with respect to the stress.
    FloatArrayF< 6 >computeDRhoDStress(const FloatArrayF< 6 > &stress) const;

    /// Computes the derivative of function r with respect to cos theta
    double computeDRDCosTheta(const double theta, const double ecc) const;

    /// Computes the second derivative of function r with respect to cos theta
    double computeDDRDDCosTheta(const double theta, const double ecc) const;


    /// Computes the derivative of sig with respect to the stress.
    FloatArrayF< 6 >computeDSigDStress() const;

    /// Computes the second derivative of rho with the respect to the stress.
    FloatMatrixF< 6, 6 >computeDDRhoDDStress(const FloatArrayF< 6 > &stress) const;

    FloatMatrixF< 6, 6 >give3dMaterialStiffnessMatrix(MatResponseMode mode, GaussPoint *gp, TimeStep *tStep) const override;

    /// Compute the 3d secant stiffness matrix.
    FloatMatrixF< 6, 6 >compute3dSecantStiffness(GaussPoint *gp, TimeStep *tStep) const;

    /// Compute the 3d tangent stiffness matrix.
    FloatMatrixF< 6, 6 >compute3dTangentStiffness(GaussPoint *gp, TimeStep *tStep) const;

    /// Compute the 1D tangent stiffness matrix.
    FloatMatrixF< 1, 1 >compute1dTangentStiffness(GaussPoint *gp, TimeStep *tStep) const;

    /// Numerical (central-difference) tangent of the full plastic+damage response (3D form also
    /// serves plane strain and axisymmetric).
    FloatMatrixF< 6, 6 >compute3dNumericalTangent(GaussPoint *gp, TimeStep *tStep) const;
    FloatMatrixF< 1, 1 >compute1dNumericalTangent(GaussPoint *gp, TimeStep *tStep) const;

    // --- 1D (uniaxial) implementation -------------------------------------
    // Dedicated 1D stress return for uniaxial stress. A single stress sigma is mapped to the
    // Haigh-Westergaard coordinates sig = sigma/3, rho = |sigma|*sqrt(2/3) and the
    // Lode angle theta = 0 in tension, pi/3 in compression. The derivatives with respect to sigma
    // are obtained from the derivatives with respect to sig and rho by the chain rule, so that the
    // response is the same as for 3D uniaxial stress. The lateral plastic strains are stored in the
    // yy and zz components of the plastic strain, since they enter the hardening and damage laws.
    // The plastic return solves a 3x3 system in the unknowns [sigma, kappaP, deltaLambda]; the
    // vertex case is never used in 1D.

    FloatMatrixF< 1, 1 >give1dStressStiffMtrx(MatResponseMode mode, GaussPoint *gp, TimeStep *tStep) const override;

    /// Perform the 1D plasticity return and return the effective stress.
    double performPlasticityReturn1d(GaussPoint *gp, double strain) const;

    /// Perform the regular 1D plastic return (no vertex case in 1D).
    double performRegularReturn1d(double &effectiveStress,
                                  ConcreteDPM2_ReturnResult &returnResult,
                                  double kappaP,
                                  GaussPoint *gp) const;

    /// Map a 1D stress to the Haigh-Westergaard coordinates.
    void computeTrialCoordinates1d(double stress, double &sig, double &rho, double &theta) const;

    /// Derivatives of sig and rho with respect to the 1D stress.
    FloatArrayF< 2 >computeDInvDStress1d(double sigma) const;

    /// Lateral component of the flow direction for uniaxial stress.
    double computeLateralFlow1d(double sigma, double tempKappa) const;

    /// Jacobian of the 1D return (unknowns [sigma, kappaP, deltaLambda]).
    FloatMatrixF< 3, 3 >compute1dJacobian(double sigma, double kappa, double deltaLambda) const;

    /// 1D derivative of the yield surface with respect to sigma.
    double computeDFDInv1d(double sigma, double tempKappa) const;

    /// 1D derivative of the plastic potential with respect to sigma.
    double computeDGDInv1d(double sigma, double tempKappa) const;

    /// 1D second derivative of the plastic potential with respect to sigma.
    double computeDDGDDInv1d(double sigma, double tempKappa) const;

    /// 1D mixed derivative of the plastic potential with respect to sigma and kappa.
    double computeDDGDInvDKappa1d(double sigma, double tempKappa) const;

    /// 1D derivative of the yield surface with respect to kappa.
    double computeDFDKappa1d(double sigma, double tempKappa) const;

    /// 1D derivative of the hardening variable with respect to the plastic multiplier.
    double computeDKappaDDeltaLambda1d(double sigma, double tempKappa) const;

    /// 1D derivative of dKappaDDeltaLambda with respect to kappa.
    double computeDDKappaDDeltaLambdaDKappa1d(double sigma, double tempKappa) const;

    /// 1D derivative of dKappaDDeltaLambda with respect to sigma.
    double computeDDKappaDDeltaLambdaDInv1d(double sigma, double tempKappa) const;

    /// Compute the 1D damage parameters (tension, compression).
    FloatArrayF< 2 >computeDamage1d(double strain, GaussPoint *gp, double alpha, double effectiveStress) const;

    /// Check for un- and reloading in the 1D damage part.
    int checkForUnAndReloading1d(double &tempEquivStrain, double &minEquivStrain, GaussPoint *gp) const;

    /// Set the characteristic length for the 1D case.
    void initDamaged1d(double kappaD, GaussPoint *gp) const;

    bool isCharacteristicMtrxSymmetric(MatResponseMode rMode) const override { return false; }

    int giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep) override;

    void saveContext(DataStream &stream, ContextMode mode) override;
    void restoreContext(DataStream &stream, ContextMode mode) override;

    /**
     * @name Plane stress stress return.
     * Stress evaluation and update of the internal (plastic and damage) variables
     * for the plane stress case. The stress evaluation also stores the algorithmic
     * (consistent) tangent of the plastic stress return in the status, propagated
     * through the strain subdivision up to the level selected by psTangentLevel;
     * givePlaneStressStiffMtrx returns it for TangentStiffness requests. The
     * influence of damage on the stiffness is deliberately not taken into account.
     * See doc/... or the hand-off note for the derivation of the formulas below.
     * The legacy generic approach (3d return mapping + out-of-plane strain
     * iteration) can be selected instead via the "oldps 1" input record
     * field (oldPlaneStressFlag), for comparative studies without rebuilding.
     */
    //@{
    FloatArrayF< 3 >giveRealStressVector_PlaneStress(const FloatArrayF< 3 > &strain, GaussPoint *gp, TimeStep *tStep) const override;

    FloatMatrixF< 3, 3 >givePlaneStressStiffMtrx(MatResponseMode mode, GaussPoint *gp, TimeStep *tStep) const override;

    FloatArrayF< 3 >performPlasticityReturn_PlaneStress(GaussPoint *gp, const FloatArrayF< 3 > &strain) const;

    /// Variant of the above with controlled subdivision depth (pssubcontrol 0 and 1).
    FloatArrayF< 3 >performPlasticityReturn_PlaneStress_Monotone(GaussPoint *gp, const FloatArrayF< 3 > &strain) const;

    /**
     * One Newton solve of the plane-stress return at a fixed trial stress.
     * If iterationsOut is given, it receives the number of iterations the
     * solve took (the loop counter, so a converged solve reports one more
     * than the number of updates actually applied).
     */
    double performRegularReturn_PlaneStress(double &s1, double &s2, double &deltaLambda,
                                            ConcreteDPM2_ReturnResult &returnResult,
                                            double kappaP,
                                            int *iterationsOut = nullptr) const;

    /**
     * Per-step statistics of the plane-stress local return, accumulated over
     * every Gauss point and reported once per time step. Successful strain
     * subdivision is otherwise completely silent, so without these counters
     * the only visible local signal is outright element deletion, which says
     * nothing about how close the return came to failing.
     *
     * Reset and reported from giveRealStressVector_PlaneStress when the time
     * step number changes, which costs nothing: tStep is already a parameter
     * there, so no lookup through the element/domain/engng-model chain is
     * needed.
     *
     * These counters live on the material and are therefore shared by every
     * integration point, unlike ConcreteDPM2Status::subdivisionDepth. They are
     * plain integers rather than atomics, so in a shared-memory parallel build
     * the increments race and the reported numbers can be too low (and the
     * maxima wrong). Only the statistics are affected: the analysis itself
     * does not depend on them, so results stay correct. Making them atomic or
     * thread local would be needed before the figures could be trusted there;
     * initializeFrom warns if they are switched on in such a build.
     */
    mutable long psStatsReturnCalls = 0;   ///< calls to the stress return
    mutable long psStatsIterTotal = 0;     ///< local Newton iterations, summed
    mutable int psStatsIterMaxCall = 0;    ///< worst single call (all its subincrements)
    mutable long psStatsSubdivCalls = 0;   ///< calls that needed subdivision
    mutable long psStatsSubincTotal = 0;   ///< subdivision events, summed
    mutable int psStatsSubdivMax = 0;      ///< deepest subdivision reached
    mutable long psStatsDeleted = 0;       ///< calls that exhausted subdivision
    mutable int psStatsStep = -1;          ///< step the counters belong to
    /**
     * Calls whose subdivision depth differed from the depth the same Gauss
     * point used at the previous global iteration of this step. This is the
     * quantity that makes the stress discontinuous in the strain; it should
     * fall to (near) zero under pssubcontrol 0.
     */
    mutable long psStatsDepthChanges = 0;

    /// Emit and reset the per-step plane-stress local return statistics.
    void reportPlaneStressStats(int stepNumber) const;

    FloatMatrixF< 4, 4 >computeJacobian_PlaneStress(const PlaneStressInvariants &inv, double kappa, double deltaLambda) const;

    /**
     * Consistent linearization of a converged plane-stress return at fixed
     * history variables: the principal trial stresses and the principal
     * direction are differentiated with respect to the Cartesian trial stress,
     * the return itself is linearized through the inverse of the Jacobi matrix
     * evaluated at the converged state, and the final principal stresses are
     * rotated back; see "Algorithmic stiffness matrix for plane stress" in the
     * accompanying document. For a group of subincrements treated as one
     * return, pass the trial stress of the group, the principal values of the
     * stress at the end of the group, and the summed plastic multiplier.
     * Throws (from inv()) if the Jacobi matrix is singular.
     * @param sigTr Trial Cartesian stress of the (sub)step or group.
     * @param s1 Converged larger in-plane principal stress.
     * @param s2 Converged smaller in-plane principal stress.
     * @param kappa Converged hardening variable.
     * @param deltaLambda Plastic multiplier of the (sub)step or group.
     */
    PlaneStressLinearization computeLinearization_PlaneStress(const FloatArrayF< 3 > &sigTr, double s1, double s2,
                                                              double kappa, double deltaLambda) const;

    /// Haigh-Westergaard invariants sig, rho, theta of {s1, s2, 0} and their derivatives w.r.t. s1, s2.
    PlaneStressInvariants computeInvariants_PlaneStress(double s1, double s2) const;

    /// Derivative of the yield function with respect to the Lode angle theta.
    double computeDFDTheta(double sig, double rho, double theta, double kappa) const;

    /// Same as computeDFDKappa, but without clipping positive values to zero.
    double computeDFDKappa_NoCutoff(double sig, double rho, double theta, double kappa) const;

    /// Derivative of function k (evolution law of kappa) with respect to the Lode angle theta.
    double computeDKDTheta(double sig, double rho, double theta, double kappa) const;

    /// f_1, f_2: derivatives of the yield function with respect to the in-plane principal stresses.
    FloatArrayF< 2 >computeDFDPrincipal_PlaneStress(const PlaneStressInvariants &inv, double kappa) const;

    /// g_1, g_2: derivatives of the plastic potential with respect to the in-plane principal stresses.
    FloatArrayF< 2 >computeDGDPrincipal_PlaneStress(const PlaneStressInvariants &inv, double kappa) const;

    /// G_ij: second derivatives of the plastic potential with respect to the in-plane principal stresses.
    FloatMatrixF< 2, 2 >computeDDGDDPrincipal_PlaneStress(const PlaneStressInvariants &inv, double kappa) const;

    /// G_i-kappa: mixed derivatives of the plastic potential with respect to the in-plane principal stresses and kappa.
    FloatArrayF< 2 >computeDDGDPrincipalDKappa_PlaneStress(const PlaneStressInvariants &inv, double kappa) const;

    /// k_1, k_2: derivatives of function k with respect to the in-plane principal stresses.
    FloatArrayF< 2 >computeDKDPrincipal_PlaneStress(const PlaneStressInvariants &inv, double kappa) const;

    /// g_3: derivative of the plastic potential with respect to the (zero) out-of-plane principal stress, needed for the out-of-plane plastic strain only.
    double computeDGDSigmaZ_PlaneStress(const PlaneStressInvariants &inv, double kappa) const;

    /// Computes the in-plane principal values s1 >= s2 and the cosine/sine of the angle defining their directions.
    void computePrincipalStress_PlaneStress(const FloatArrayF< 3 > &s, double &s1, double &s2, double &c, double &sn) const;

    /// Transforms in-plane principal stresses back to the Cartesian plane-stress components, using the directions given by c = cos(phi), sn = sin(phi).
    FloatArrayF< 3 >transformPrincipalToGlobal_PlaneStress(double s1, double s2, double c, double sn) const;

    /// Elastic plane stress stiffness matrix D* built from eM, nu.
    FloatMatrixF< 3, 3 >givePlaneStressElasticStiffness() const;

    /// Elastic plane stress compliance matrix C* built from eM, nu.
    FloatMatrixF< 3, 3 >givePlaneStressElasticCompliance() const;

    /// Embeds a plane-stress triplet {x, y, xy} into the full 6-component Voigt form {x, y, zz, 0, 0, xy}.
    static FloatArrayF< 6 >embedPlaneStress(const FloatArrayF< 3 > &v, double zz = 0.);

    /// Applies the damage split (computeAlpha + computeDamage + damageFlag switch) to obtain the nominal stress from the effective stress. Shared by the 3d and plane stress drivers.
    FloatArrayF< 6 >computeNominalStress(const FloatArrayF< 6 > &strain6,
                                         const FloatArrayF< 6 > &effStress6,
                                         const FloatMatrixF< 6, 6 > &D,
                                         double dt,
                                         GaussPoint *gp,
                                         TimeStep *tStep,
                                         double &alpha) const;
    //@}

protected:
    std::unique_ptr<MaterialStatus> CreateStatus(GaussPoint *gp) const override;
};
} //end namespace oofem
#endif
