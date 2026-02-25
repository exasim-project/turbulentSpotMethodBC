/*
 * This file is part of Insight CAE, a workbench for Computer-Aided Engineering 
 * Copyright (C) 2014  Hannes Kroeger <hannes@kroegeronline.net>
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * =========================================================================
 * MAJOR MODIFICATIONS:
 *
 * - Removed dependency on libraries vtk and boost
 * - Removed inheritance from cloud
 * - Removed unused header includes
 * - Added comments
 * (Jonathan Schmitt <jonathan.schmitt@kit.edu) 
 * Date: 2025-07-16
 * 
 * Copyright (C) 2025 Jonathan Schmitt <jonathan.schmitt@kit.edu> (for modifications)
 *
 * This modified file is licensed under the GNU General Public License
 * as published by the Free Software Foundation, either version 2 of the
 * License, or (at your option) any later version.
 * =========================================================================
 */

 /*---------------------------------------------------------------------------*\
 Class
     Foam::inflowGeneratorFvPatchVectorField
  
 Group
     grpInletBoundaryConditions
  
 Description
     The \c inflowGeneratorFvPatchVectorField is a turbulent spot method based velocity inlet
     boundary condition to generate synthetic turbulence fields based on integral length scales, 
     Reynolds-stress tensor and mean velocity. 
     The integral length scales that must be provided must be based on the formula of the length scales of chapter 3.4. of the paper 
     of Kroeger & Kornev (2018) multiplied by a factor of 2., so the limits of integration must be -infinity and infinity.
     Two types of vortons are available:
        - \c inflowGenerator<anisotropicVortonPseudoInverse> which corresponds to type L
        - \c inflowGenerator<anisotropicVortonAnalyticCalcL#> which corresponds to type R, where `#` can be 1, 2, or 3: 
        Although the chosen length scale is overwritten for the R type, for Linput all length scales must be provided with physically sensible values,
        as the maximum of the components for each face is compared to the maximum of the faces edge length and if the first is two times bigger, then no vorton queue for this face is set up.
    In contrast to the handling of the Reynolds-stresses, the integral length scales that are prescribed are not transformed,
    as this is not possible due to the integration of the two-point autocovariance functions that prevents an easy transformation afterwards. Therefore the prescribed integral length scales
    are actually the integral length scales of the principal coordinate system not of the laboratory coordinate system.  
  
     Reference:
     \verbatim
             Kroeger, H. & Kornev, N. (2018).
             Generation of divergence free synthetic inflow turbulence with arbitrary anisotropy.
             Computers and Fluids, 165, 78-88.
             DOI:10.1016/j.compfluid.2018.01.018
     \endverbatim
  
 Usage
     Example of the boundary condition specification:
     \verbatim
     <patchName>
     {
        // Mandatory entries
        type                    inflowGenerator<anisotropicVortonPseudoInverse>;
        RInput                  <PatchFunction1>;
        UMeanInput              <PatchFunction1>;
        LInput                  <PatchFunction1>;
        calibrationFactorInput  <PatchFunction1>;
        vortonDensityInput      <PatchFunction1>;
  
        // e.g.
        // RInput                   uniform (<Rxx> <Rxy> <Rxz> <Ryy> <Ryz> <Rzz>);
        // UMeanInput               uniform (<Ux> <Uy> <Uz>);
        // LInput                   uniform (<Lx> <Ly> <Lz>);
        // calibrationFactorInput   uniform 1;
        // vortonDensityInput       uniform <c>;

  
        // Optional entries
        scaleToMassflow        <bool>;

        // Inherited entries
         ...
     }

     \endverbatim
  
     where the entries mean:
     \table
       Property     | Description                                                           | Type       | Reqd | Deflt
       type         | Type name: inflowGenerator<T>                                         | word       | yes  | -
                    | T = anisotropicVortonPseudoInverse or anisotropicVortonAnalyticCalcL# |            |      | 
                    | # = 1 or 2 or 3                                                       |            |      | 
       RInput       | Reynolds-stress tensor field                                          | PatchFunction1<symmTensor>    | yes  | -
       UMeanInput   | Mean velocity field                                                   | PatchFunction1<vector>        | yes  | -
       LInput       | Integral-length scale field                                           | PatchFunction1<vector>        | yes  | -
                    | based on the definition with integration limits -infinity and infinity|                               |      | 
       calibrationFactorInput       | Scaling factor for fluctuations                       | PatchFunction1<scalar>        | yes  | -
       vortonDensityInput       | Vortondensity c (Eqn. (22))                               | PatchFunction1<scalar>        | no   | -
       scaleToMassflow    | Scale generated field to ensure constant flux across boundary   | bool       | no   | true
     \endtable
  
  
 Note

  
 SourceFiles
     inflowGeneratorFvPatchVectorField.C
     inflowGeneratorFvPatchVectorFieldFwd.C
  
 \*---------------------------------------------------------------------------*/

#ifndef inflowGeneratorFvPatchVectorField_H
#define inflowGeneratorFvPatchVectorField_H

#include "structurebasedinflowgenerator.H"

#include "fixedValueFvPatchField.H"
#include "fvPatchFieldMapper.H"
#include "PstreamReduceOps.H"
#include "PstreamCombineReduceOps.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{




/*---------------------------------------------------------------------------*\
                     Class inflowGeneratorFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/




template<class TurbulentStructure>
class inflowGeneratorFvPatchVectorField
: public fixedValueFvPatchField<vector>
{

public:
    typedef
        StructureBasedInflowGenerator<TurbulentStructure,face,SubList,const pointField&>
        structureBasedInflowGenerator;

    
protected:

    autoPtr<structureBasedInflowGenerator> inflowGenerator_; // handles the vortons and provides the fluctuation field

    label curTimeIndex_;

    Switch scaleToMassflow_;

public:

    //- Runtime type information
    TypeName("inflowGenerator");


    // Constructors

        //- Construct from patch and internal field
        inflowGeneratorFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        inflowGeneratorFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given inflowGeneratorFvPatchVectorField
        //  onto a new patch
        inflowGeneratorFvPatchVectorField
        (
            const inflowGeneratorFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        inflowGeneratorFvPatchVectorField
        (
            const inflowGeneratorFvPatchVectorField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchField<vector> > clone() const
        {
            return tmp<fvPatchField<vector> >
            (
                new inflowGeneratorFvPatchVectorField(*this)
            );
        }


        //- Construct as copy setting internal field reference
        inflowGeneratorFvPatchVectorField
        (
            const inflowGeneratorFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<vector> > clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<vector> >
            (
                new inflowGeneratorFvPatchVectorField(*this, iF)
            );
        }


    // Member functions


    // Mapping functions

	//- Map (and resize as needed) from self given a mapping object
	virtual void autoMap
	(
	    const fvPatchFieldMapper&
	);
	
	//- Reverse map the given fvPatchField onto this fvPatchField
	virtual void rmap
	(
	    const fvPatchField<vector>&,
	    const labelList&
	);

    virtual void updateCoeffs();

    //- Write
    virtual void write(Ostream&) const;

    inline const objectRegistry & db() const { return fixedValueFvPatchVectorField::db(); }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


#include "inflowGeneratorFvPatchVectorField.C"

#endif

// ************************************************************************* //
