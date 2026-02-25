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
 * - Adjust anisotropic vortons to those that are provided by anisotropicvorton.H/.C 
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

/**
 * @file inflowGeneratorFvPatchVectorFieldFwd.C
 * 
 * @brief Adding turbulent structures to the runTimeSelectionTable.
 * 
 * @details /
 */

#include "inflowGeneratorFvPatchVectorField.H"
#include "fixedValueFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"

#include "turbulentStructures/anisotropicvorton.H"
#include "turbulentStructures/hatspot.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define makeInflowGeneratorFvPatchField(spotType)                   	\
                                                                        \
typedef inflowGeneratorFvPatchVectorField<spotType>                     \
inflowGeneratorFvPatchVectorField##spotType;                            \
                                                                        \
defineTemplateTypeNameAndDebugWithName(                                 \
    inflowGeneratorFvPatchVectorField##spotType,                        \
    "inflowGenerator<"#spotType">", 0);                                 \
                                                                        \
addToRunTimeSelectionTable                                              \
(                                                                       \
    fvPatchVectorField,                                                 \
    inflowGeneratorFvPatchVectorField##spotType,                        \
    patch                                                               \
);                                                                      \
                                                                        \
addToRunTimeSelectionTable                                              \
(                                                                       \
    fvPatchVectorField,                                                 \
    inflowGeneratorFvPatchVectorField##spotType,                        \
    dictionary                                                          \
);                                                                      \
                                                                        \
addToRunTimeSelectionTable                                              \
(                                                                       \
    fvPatchVectorField,                                                 \
    inflowGeneratorFvPatchVectorField##spotType,                        \
    patchMapper                                                         \
)                                                                       \
    
// add the Turbulent Structure Types to the runTimeSelectionTable

// anisotropicVortonPseudoInverse (= type L)
typedef anisotropicVorton<
PseudoInverseAnisotropicVortonParametersComputer<
MaxLengthResolvedByMaxEdge> >
anisotropicVortonPseudoInverse;

makeInflowGeneratorFvPatchField(anisotropicVortonPseudoInverse);


// anisotropicVortonAnalyticCalc# (= type R) 
// # = L1
typedef anisotropicVorton<
AnalyticAnisotropicVortonParametersComputer<
MaxLengthResolvedByMaxEdge,CalculateL1Tag> >
anisotropicVortonAnalyticCalcL1;

makeInflowGeneratorFvPatchField(anisotropicVortonAnalyticCalcL1);

// # = L2
typedef anisotropicVorton<
AnalyticAnisotropicVortonParametersComputer<
MaxLengthResolvedByMaxEdge,CalculateL2Tag> >
anisotropicVortonAnalyticCalcL2;

makeInflowGeneratorFvPatchField(anisotropicVortonAnalyticCalcL2);

// # = L3
typedef anisotropicVorton<
AnalyticAnisotropicVortonParametersComputer<
MaxLengthResolvedByMaxEdge,CalculateL3Tag> >
anisotropicVortonAnalyticCalcL3;

makeInflowGeneratorFvPatchField(anisotropicVortonAnalyticCalcL3);

// hatSpot
makeInflowGeneratorFvPatchField(hatSpot);

} // End namespace Foam

// ************************************************************************* //
