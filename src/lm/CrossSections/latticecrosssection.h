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
 *               Copyright (C) 1993 - 2026   Borek Patzak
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

#ifndef latticecrosssection_h
#define latticecrosssection_h

#include "lm/Materials/latticestructuralmaterial.h"
#include "crosssection.h"
#include "classfactory.h"

///@name Input fields for LatticeCrossSection
//@{
#define _IFT_LatticeCrossSection_Name "latticecs"
#define _IFT_LatticeCrossSection_Material "material"
#define _IFT_LatticeCrossSection_area "area"
#define _IFT_LatticeCrossSection_thickness "thickness"
#define _IFT_LatticeCrossSection_MaterialNumber "material"
#define _IFT_LatticeCrossSection_iy "iy"
#define _IFT_LatticeCrossSection_iz "iz"
#define _IFT_LatticeCrossSection_ik "ik"
#define _IFT_LatticeCrossSection_shearcoeff "shearcoeff"
#define _IFT_LatticeCrossSection_shearareay "shearareay"
#define _IFT_LatticeCrossSection_shearareaz "shearareaz"
#define _IFT_LatticeCrossSection_shape "shape"
#define _IFT_LatticeCrossSection_radius "radius"
#define _IFT_LatticeCrossSection_nLayers "nlayers"

//@}

namespace oofem {
class GaussPoint;
class Element;
class FloatArray;
class FloatMatrix;
typedef GaussPoint IntegrationPoint;

/**
 * Base class for all structural lattice cross section models.
 * Keeps track of the lattice material, the geometric thickness (for 2d elements)
 *
 */
class LatticeCrossSection : public CrossSection
{
protected:
    int materialNumber = 0; ///< Material number
    double area = 0.;
    double iy = 0.;
    double iz = 0.;
    double ik = 0.;
    double beamshearcoeff = 0.;
    double shearareay = 0.;
    double shearareaz = 0.;
  /// Cross-section shape: 0 = polygon/facet (from polycoords), 1 = circular (from radius),
  /// 2 = rectangular (from 4 vertices), 3 = generic/property-defined (area/iy/iz/ik given directly,
  /// no geometry). For shapes 0/1/2 a user-supplied property overrides the geometry-derived value.
  int shape = 0;
  double radius = 0.;
  /// Number of through-thickness layers of a shell (layering is driven by the element's shellnormal,
  /// not by the shape). 1 = single material point at the centroid (default).
  int nLayers = 1;

public:
    /**
     * Constructor. Creates cross section with given number, belonging to given domain.
     * @param n Cross section number.
     * @param d Domain to which new cross section will belong.
     */
    LatticeCrossSection(int n, Domain *d) : CrossSection(n, d)
    {
        materialNum = 0;
        crossSectionType = CS_LatticeStructuralCapability;
    }
    /// Destructor.
    virtual ~LatticeCrossSection() { }

    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;

    /**
     * Shear area used by an element: shearareay/shearareaz if given, else shearcoeff times the
     * element area if shearcoeff is given, else the default coefficient times the element area.
     * @param key CS_ShearAreaY or CS_ShearAreaZ.
     * @param elementArea Area used by the element.
     * @param defaultCoeff Shear coefficient of the section shape.
     */
    double giveShearArea(CrossSectionProperty key, double elementArea, double defaultCoeff);

    int testCrossSectionExtension(CrossSectExtension ext) override { return this->crossSectionType; }

    /**
     * Computes the real stress vector for given strain and integration point.
     * The service should use previously reached equilibrium history variables. Also
     * it should update temporary history variables in status according to newly reached state.
     * The temporary history variables are moved into equilibrium ones after global structure
     * equilibrium has been reached by iteration process.
     * Elements should always pass their requests to their cross section model, which
     * performs necessary integration over its volume and invokes necessary material
     * services for corresponding material model defined for given integration point.
     * @param answer Contains result.
     * @param gp Integration point.
     * @param reduthiscedF Deformation gradient in reduced form.
     * @param tStep Current time step (most models are able to respond only when tStep is current time step).
     */
    //@{
    // Pass all calls to the material

    double giveLatticeStress1d(double strain, GaussPoint *gp, TimeStep *tStep) const;

    FloatArrayF< 3 >giveLatticeStress2d(const FloatArrayF< 3 > &strain, GaussPoint *gp, TimeStep *tStep) const;

    FloatArrayF< 6 >giveLatticeStress3d(const FloatArrayF< 6 > &strain, GaussPoint *gp, TimeStep *tStep) const;

    FloatArrayF< 6 >giveFrameForces3d(const FloatArrayF< 6 > &strain, GaussPoint *gp, TimeStep *tStep) const;

    FloatMatrixF< 1, 1 >give1dStiffnessMatrix(MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) const;

    FloatMatrixF< 3, 3 >give2dStiffnessMatrix(MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) const;

    FloatMatrixF< 6, 6 >give3dStiffnessMatrix(MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) const;

    FloatMatrixF< 6, 6 >give3dFrameStiffnessMatrix(MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) const;
    //@}

    LatticeStructuralMaterial *giveLatticeMaterial() const;

    int checkConsistency() override;

    int giveIPValue(FloatArray &answer, GaussPoint *ip, InternalStateType type, TimeStep *tStep) override;

    Material *giveMaterial(IntegrationPoint *ip) const override;
    int giveMaterialNumber() const { return this->materialNum; }
    void setMaterialNumber(int matNum) { this->materialNum = matNum; }

    int packUnknowns(DataStream &buff, TimeStep *tStep, GaussPoint *gp) override;
    int unpackAndUpdateUnknowns(DataStream &buff, TimeStep *tStep, GaussPoint *gp) override;
    int estimatePackSize(DataStream &buff, GaussPoint *gp) override;

    // identification and auxiliary functions
    const char *giveClassName() const override { return "LatticeCrossSection"; }
    const char *giveInputRecordName() const override { return _IFT_LatticeCrossSection_Name; }

    // Un-hide the base give(CrossSectionProperty, ...) overloads: declaring give(int,...)
    // below would otherwise hide them (they answer a different question - section vs material property).
    using CrossSection::give;
    virtual double give(int aProperty, GaussPoint *gp) const override;
    
  int giveShape() const { return shape; }
  double giveRadius() const { return radius; }
  int giveNLayers() const { return nLayers; }

    //    void giveCharMaterialStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep);


    CrossSectExtension crossSectionType;
private:
    int materialNum;
};
} // end namespace oofem
#endif // structuralcrosssection_h
