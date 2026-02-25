/*
 * This file is part of LeMoS-inflowgenerator
 * Copyright (C) 2023 LeMoS https://www.lemos.uni-rostock.de/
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
 * - Changed file ending from ".h" to ".H"
 * - Removed dependency on libraries vtk and boost and Insight CAE's fielddataprovider files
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
 * 
 */

/**
 * @file inflowgeneratorbase.H
 * 
 * @brief Defines the InflowGeneratorBase class.
 * Abstract base class containing variables for storing and reading fields that are needed for an inflowgenerator.
 * 
 * @details Data member fields could be updated  by using updateFieldData(). The currentTime_ is separately updated by using updateCurrentTime().
 */

#ifndef FOAM_INFLOWGENERATORBASE_H
#define FOAM_INFLOWGENERATORBASE_H

#include "autoPtr.H"
#include "fvCFD.H"
#include "globalPatch/globalPatch.H"

namespace Foam {

template
<
    class Face,
    template<class> class FaceList,
    class PointField
>
class InflowGeneratorBase
 : public UniPrimitivePatch<Face, FaceList, PointField>
{
    // Data members
protected:
    scalar currentTime_;

public:
    // calibrationFactor
    autoPtr<PatchFunction1<scalar>> calibrationFactorInput_;
    scalarField calibrationFactor_;

    // vortonDensity
    autoPtr<PatchFunction1<scalar>> vortonDensityInput_;
    scalarField vortonDensity_;

    // R
    autoPtr<PatchFunction1<symmTensor>> RInput_;
    symmTensorField R_;

    // UMean
    autoPtr<PatchFunction1<vector>> UMeanInput_;
    vectorField UMean_;

    // L
    autoPtr<PatchFunction1<vector>> LInput_;
    vectorField L_;

protected:
    const polyMesh* mesh_;

public:
    // Constructor
    // Fields initialized with method value of PatchFunction1
    template<class ...Args>
    InflowGeneratorBase
    (
        scalar t0,
        autoPtr<PatchFunction1<scalar>> calibrationFactorInput,
        autoPtr<PatchFunction1<scalar>> vortonDensityInput,
        autoPtr<PatchFunction1<symmTensor>> RInput,
        autoPtr<PatchFunction1<vector>> UMeanInput,
        autoPtr<PatchFunction1<vector>> LInput,
        const polyMesh* mesh,
        Args&&... addArgs
    )
        : UniPrimitivePatch<Face, FaceList, PointField>(
            std::forward<Args>(addArgs)... ),
        currentTime_(t0),
        calibrationFactorInput_((calibrationFactorInput)),
        calibrationFactor_(valCalibrationFactorInput(t0)),
        vortonDensityInput_((vortonDensityInput)),
        vortonDensity_(valVortonDensityInput(t0)),
        RInput_((RInput)),
        R_(valRInput(t0)),
        UMeanInput_((UMeanInput)),
        UMean_(valUMeanInput(t0)),
        LInput_((LInput)),
        L_(valLInput(t0)),
        mesh_(mesh)
    {}


    // Constructor
    // Fields initialized directly through arguments
    template<class ...Args>
    InflowGeneratorBase
    (
        scalar t0,
        autoPtr<PatchFunction1<scalar>> calibrationFactorInput,
        autoPtr<PatchFunction1<scalar>> vortonDensityInput,
        autoPtr<PatchFunction1<symmTensor>> RInput,
        autoPtr<PatchFunction1<vector>> UMeanInput,
        autoPtr<PatchFunction1<vector>> LInput,
        const scalarField& calibrationFactor0,
        const scalarField& vortonDensity0,
        const symmTensorField& R0,
        const vectorField& UMean0,
        const vectorField& L0,
        const polyMesh* mesh,
        Args&&... addArgs
    )
        : UniPrimitivePatch<Face, FaceList, PointField>(
            std::forward<Args>(addArgs)... ),
        currentTime_(t0),
        calibrationFactorInput_((calibrationFactorInput)),
        calibrationFactor_(calibrationFactor0),
        vortonDensityInput_((vortonDensityInput)),
        vortonDensity_(vortonDensity0),
        RInput_((RInput)),
        R_(R0),
        UMeanInput_((UMeanInput)),
        UMean_(UMean0),
        LInput_((LInput)),
        L_(L0),
        mesh_(mesh)
    {}

    // Copy constructor
    InflowGeneratorBase(const InflowGeneratorBase& other)
        : UniPrimitivePatch<Face, FaceList, PointField>(other),
        currentTime_(other.currentTime_),
        calibrationFactorInput_(other.calibrationFactorInput_ ? other.calibrationFactorInput_.clone() : nullptr),
        calibrationFactor_(other.calibrationFactor_), 
        vortonDensityInput_(other.vortonDensityInput_ ? other.vortonDensityInput_.clone() : nullptr),
        vortonDensity_(other.vortonDensity_), 
        RInput_(other.RInput_ ? other.RInput_.clone() : nullptr),
        R_(other.R_),
        UMeanInput_(other.UMeanInput_ ? other.UMeanInput_.clone() : nullptr),
        UMean_(other.UMean_),
        LInput_(other.LInput_ ? other.LInput_.clone() : nullptr),
        L_(other.L_),
        mesh_(other.mesh_)
    {}

    // Member functions
    // calibrationFactor functions
    tmp<scalarField> valCalibrationFactorInput(const scalar& t) const
    {
        return calibrationFactorInput_->value(t);
    }

    const scalarField& accessCalibrationFactor() const
    {
        return calibrationFactor_;
    }

    // vortonDensity functions
    tmp<scalarField> valVortonDensityInput(const scalar& t) const
    {
        return vortonDensityInput_->value(t);
    }

    const scalarField& accessVortonDensity() const
    {
        return vortonDensity_;
    }

    // R functions
    tmp<symmTensorField> valRInput(const scalar& t) const
    {
        return RInput_->value(t);
    }

    const symmTensorField& accessR() const
    {
        return R_;
    }

    // UMean functions
    tmp<vectorField> valUMeanInput(const scalar& t) const
    {
        return UMeanInput_->value(t);
    }

    const vectorField& accessUMean() const
    {
        return UMean_;
    }

    // L functions
    tmp<vectorField> valLInput(const scalar& t) const
    {
        return LInput_->value(t);
    }

    const vectorField& accessL() const
    {
        return L_;
    }

    // Copy new values to the field variables, if they are time-dependent
    void updateFieldData(const scalar& t)
    {
        if (!calibrationFactorInput_->constant()) calibrationFactor_ = valCalibrationFactorInput(t);
        if (!vortonDensityInput_->constant()) vortonDensity_ = valVortonDensityInput(t);
        if (!RInput_->constant()) R_ = valRInput(t);
        if (!UMeanInput_->constant()) UMean_ = valUMeanInput(t);
        if (!LInput_->constant()) L_ = valLInput(t);
    }

    // Write the input data to the output stream
    void writeInputData(Ostream& os) const
    {
        if (calibrationFactorInput_) calibrationFactorInput_->writeData(os);
        if (vortonDensityInput_) vortonDensityInput_->writeData(os);
        if (RInput_) RInput_->writeData(os);
        if (UMeanInput_) UMeanInput_->writeData(os);
        if (LInput_) LInput_->writeData(os);
    }

    // Update the current time to the given time
    void updateCurrentTime(scalar toTime)
    {
        currentTime_=toTime;
    }

    // Computing the velocity fluctuation field
    virtual tmp<vectorField> fluctuation() const =0;

    // Compute the velocity field at the current time
    tmp<vectorField> turbulentField() const
    {
        return valUMeanInput(currentTime_) + fluctuation();
    }

};

} // namespace Foam

#endif // FOAM_INFLOWGENERATORBASE_H
