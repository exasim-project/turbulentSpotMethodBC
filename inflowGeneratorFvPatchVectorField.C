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
 * - Removed dependency on Insight CAE's fielddataprovider files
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

 
 /*
 explanation (1): the boolean value is set to false in order to avoid inserting vortons during mapping,
 as this requires meaningful field values for UMean, R, L, etc. (see structurebasedinflowgenerator.H),
 which are not available while at least reconstructing the field.
 */


#include "inflowGeneratorFvPatchVectorField.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //



// Constructor
template<class TurbulentStructure>
inflowGeneratorFvPatchVectorField<TurbulentStructure>::inflowGeneratorFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),

    inflowGenerator_(new structureBasedInflowGenerator(
        false,
        this->db().time().value(),
        nullptr,
        nullptr,
        nullptr,
        nullptr,
        nullptr,
        scalarField(patch().size(), Zero),
        scalarField(patch().size(), Zero),
        symmTensorField(patch().size(), Zero),
        vectorField(patch().size(), Zero),
        vectorField(patch().size(), Zero),
        &this->patch().boundaryMesh().mesh(),
        this->patch().patch()
        ) ),

    curTimeIndex_(-1),
    scaleToMassflow_(true)
{}




// Mapping constructor.This is called during decomposePar and reconstructPar
// Map data from a given inflowGeneratorFvPatchVectorField object (ptf) to the current object by keeping the patch.
template<class TurbulentStructure>
inflowGeneratorFvPatchVectorField<TurbulentStructure>::inflowGeneratorFvPatchVectorField
(
    const inflowGeneratorFvPatchVectorField<TurbulentStructure>& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper),
    
    inflowGenerator_( new structureBasedInflowGenerator(
        false, // see explanation (1) above
        this->db().time().value(),
        ptf.inflowGenerator_->calibrationFactorInput_.clone(this->patch().patch()),
        ptf.inflowGenerator_->vortonDensityInput_.clone(this->patch().patch()),
        ptf.inflowGenerator_->RInput_.clone(this->patch().patch()),
        ptf.inflowGenerator_->UMeanInput_.clone(this->patch().patch()),
        ptf.inflowGenerator_->LInput_.clone(this->patch().patch()),
        scalarField (ptf.inflowGenerator_->accessCalibrationFactor(),mapper),
        scalarField (ptf.inflowGenerator_->accessVortonDensity(),mapper),
        symmTensorField (ptf.inflowGenerator_->accessR(),mapper),
        vectorField (ptf.inflowGenerator_->accessUMean(),mapper),
        vectorField (ptf.inflowGenerator_->accessL(),mapper),
        &this->patch().boundaryMesh().mesh(),
        this->patch().patch()
        )
    ),

    curTimeIndex_(-1),
    scaleToMassflow_(ptf.scaleToMassflow_)
{
    // only called during decomposePar but not during reconstructPar
    // pick out vortons on current processor mesh:
    if (mapper.direct() && (&mapper.directAddressing()) && mapper.directAddressing().size())
    {

        const labelList& addr = mapper.directAddressing();

        HashTable<label, label, Foam::Hash<label> > inverseAddr;
        forAll(addr, j)
        {
            inverseAddr.insert(addr[j], j);
        }

        for (label otherFaceI=0; otherFaceI<ptf.fvPatchField::size(); ++otherFaceI)
        {
            if (inverseAddr.found(otherFaceI))
            {
                label myFaceI=inverseAddr[otherFaceI];
                this->inflowGenerator_->queues_.set(
                            myFaceI,
                            new vortonQueue<TurbulentStructure>(
                                ptf.inflowGenerator_->queues_[otherFaceI]
                                ));
            }
        }
    }
    else
    {
        // create new vortons, if meshes don't match
    }

}



// Constructor using a dictionary
template<class TurbulentStructure>
inflowGeneratorFvPatchVectorField<TurbulentStructure>::inflowGeneratorFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
    :
    fixedValueFvPatchVectorField(p, iF, dict),

    inflowGenerator_(new structureBasedInflowGenerator(
            true,
            this->db().time().value(),
            PatchFunction1<scalar>::New(patch().patch(), "calibrationFactorInput", dict),
            PatchFunction1<scalar>::New(patch().patch(), "vortonDensityInput", dict),
            PatchFunction1<symmTensor>::New(patch().patch(), "RInput", dict),
            PatchFunction1<vector>::New(patch().patch(), "UMeanInput", dict),
            PatchFunction1<vector>::New(patch().patch(), "LInput", dict),
            &this->patch().boundaryMesh().mesh(),
            this->patch().patch()
        )
    ),

    curTimeIndex_(-1),
    scaleToMassflow_(dict.lookupOrDefault("scaleToMassflow", true))
{
    if (dict.found("vortons"))
    {
        this->inflowGenerator_->readVortons(dict.lookup("vortons"));
    }
}



// Copy Constructor
template<class TurbulentStructure>
inflowGeneratorFvPatchVectorField<TurbulentStructure>::inflowGeneratorFvPatchVectorField
(
    const inflowGeneratorFvPatchVectorField& ptf
)
: fixedValueFvPatchVectorField(ptf),

  inflowGenerator_(new structureBasedInflowGenerator(
      static_cast<const structureBasedInflowGenerator&>(ptf.inflowGenerator_()) // typecast to enforce call of copy constructor
      ) ),

  curTimeIndex_(ptf.curTimeIndex_),
  scaleToMassflow_(ptf.scaleToMassflow_)
{}



// Copy Constructor with internal field
template<class TurbulentStructure>
inflowGeneratorFvPatchVectorField<TurbulentStructure>::inflowGeneratorFvPatchVectorField
(
    const inflowGeneratorFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
: fixedValueFvPatchVectorField(ptf, iF),

  inflowGenerator_(new structureBasedInflowGenerator(
      static_cast<const structureBasedInflowGenerator&>(ptf.inflowGenerator_()) // typecast to enforce call of copy constructor
      ) ),

  curTimeIndex_(ptf.curTimeIndex_),
  scaleToMassflow_(ptf.scaleToMassflow_)
{}




// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// Mapping function by using a given mapping object. Not mandatory for every use case.
template<class TurbulentStructure>
void inflowGeneratorFvPatchVectorField<TurbulentStructure>::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fixedValueFvPatchVectorField::autoMap(m);

    if (this->inflowGenerator_->calibrationFactorInput_) this->inflowGenerator_->calibrationFactorInput_->autoMap(m);
    if (this->inflowGenerator_->vortonDensityInput_) this->inflowGenerator_->vortonDensityInput_->autoMap(m);
    if (this->inflowGenerator_->RInput_) this->inflowGenerator_->RInput_->autoMap(m);
    if (this->inflowGenerator_->UMeanInput_) this->inflowGenerator_->UMeanInput_->autoMap(m);
    if (this->inflowGenerator_->LInput_) this->inflowGenerator_->LInput_->autoMap(m);
}

// Reverse mapping: map data from the decomposed fields back to one field. Only needed during reconstructPar.
template<class TurbulentStructure>
void inflowGeneratorFvPatchVectorField<TurbulentStructure>::rmap
(
    const fvPatchField<vector>& ptf,
    const labelList& addr
)
{
    fixedValueFvPatchVectorField::rmap(ptf, addr);
    
    const inflowGeneratorFvPatchVectorField<TurbulentStructure>& tiptf =
      refCast<const inflowGeneratorFvPatchVectorField<TurbulentStructure> >(ptf);

    // insert vortons
    for (label otherFaceI=0; otherFaceI<tiptf.fvPatchField::size(); ++otherFaceI)
    {
        label myFaceI = addr[otherFaceI];

        inflowGenerator_->queues_.set(
                myFaceI,
                new vortonQueue<TurbulentStructure>(
                    tiptf.inflowGenerator_->queues_[otherFaceI]
                )
        );
    } 
  
    if (this->inflowGenerator_->calibrationFactorInput_)
    {
        this->inflowGenerator_->calibrationFactorInput_->rmap(tiptf.inflowGenerator_->calibrationFactorInput_(), addr);
    }

    if (this->inflowGenerator_->vortonDensityInput_)
    {
        this->inflowGenerator_->vortonDensityInput_->rmap(tiptf.inflowGenerator_->vortonDensityInput_(), addr);
    }

    if (this->inflowGenerator_->RInput_)
    {
        this->inflowGenerator_->RInput_->rmap(tiptf.inflowGenerator_->RInput_(), addr);
    }

    if (this->inflowGenerator_->UMeanInput_)
    {
        this->inflowGenerator_->UMeanInput_->rmap(tiptf.inflowGenerator_->UMeanInput_(), addr);
    }

    if (this->inflowGenerator_->LInput_)
    {
        this->inflowGenerator_->LInput_->rmap(tiptf.inflowGenerator_->LInput_(), addr);
    }

}



// Calculate the synthetic turbulent field
template<class TurbulentStructure>
void inflowGeneratorFvPatchVectorField<TurbulentStructure>::updateCoeffs()
{
  if (this->updated())
  {
      return;
  }

  if (curTimeIndex_ != this->db().time().timeIndex())
  {
    // updates first all fields of the StructureBasedInflowGenerator object and then the vorton-queues
    this->inflowGenerator_->advance( this->db().time().value() );

    // calculates first the velocity fluctuations produced by all TurbulentStructure's based on the current vortons
    // and adds this field then to the mean velocity field.
    vectorField turbField( this->inflowGenerator_->turbulentField() );

    scalar rescale=1.0;

    if (scaleToMassflow_)
    {
     scalar meanflux = gSum(this->inflowGenerator_->valUMeanInput(this->db().time().value()) & this->patch().Sf());
     scalar turbflux = gSum(turbField & this->patch().Sf());
     rescale = meanflux/turbflux;
     Info
        <<"Inflow generator ["<<this->patch().name()<<"]:"
        <<" mean="<<meanflux<<"/turb="<<turbflux
        <<", scale field by " << rescale << endl;
    }

    // assign the calculated field to the boundary field
    this->fixedValueFvPatchField<vector>::operator==( turbField * rescale );
    curTimeIndex_ = this->db().time().timeIndex();

  }

  this->fixedValueFvPatchField<vector>::updateCoeffs();
}


template<class TurbulentStructure>
void inflowGeneratorFvPatchVectorField<TurbulentStructure>::write(Ostream& os) const
{
    os.writeKeyword("scaleToMassflow") << scaleToMassflow_ <<token::END_STATEMENT<<nl;

    // write the number of vortons inside a queue followed by the position of the vortons
    this->inflowGenerator_->writeVortons( os.writeKeyword("vortons") << token::SPACE ) << token::END_STATEMENT << nl;
    
    // write the input data of the inflow generator: calibrationFactor, vortonDensity, R, UMean, L
    this->inflowGenerator_->writeInputData(os);

    this->fixedValueFvPatchVectorField::write(os);

}




} // End namespace Foam

// ************************************************************************* //
