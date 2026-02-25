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
 * - Removed dependency on library vtk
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
 * @file structurebasedinflowgenerator.H
 * 
 * @brief Defines the StructureBasedInflowGenerator class.
 * Class for storing a PtrList of vortonQueue's of TurbulentStructure's (template argument). 
 * As being a derived From InflowGeneratorBase, it contains variables for storing and reading fields.
 * 
 * @details Contains the member function fluctuation() which calculates the velocity fluctuations
 * produced by all TurbulentStructure's over all processors.
 * An autoPtr to an object of this class is used in inflowGeneratorFvPatchVectorField for enabling
 * the calculation of the velocity fluctuations based on the turbulent spot method.
 */
 
#ifndef FOAM_STRUCTUREBASEDINFLOWGENERATOR_H
#define FOAM_STRUCTUREBASEDINFLOWGENERATOR_H

#include "globalPatch/globalPatch.H"
#include "recursiveapply.H"
#include "inflowgeneratorbase.H"
#include "vortonqueue.H"
#include "PstreamReduceOps.H"

namespace Foam {

template
<
    class TurbulentStructure,
    class Face,
    template<class> class FaceList,
    class PointField
>
class StructureBasedInflowGenerator
        : public InflowGeneratorBase<Face, FaceList, PointField>
{

    // Data members
protected:
    autoPtr<globalPatch> globalPatch_;

public:
    PtrList<vortonQueue<TurbulentStructure> > queues_;

    // Copy Constructor
    StructureBasedInflowGenerator(
            const StructureBasedInflowGenerator& other
            )
        : InflowGeneratorBase<Face, FaceList, PointField>( other )
    {   
        // set size of queues_ to the size of the patch
        queues_.setSize(other.queues_.size());

        // initialize all queues based on the queues of the other object
        forAll(queues_, qi)
        {
            queues_.set(
                        qi,
                        new vortonQueue<TurbulentStructure>(
                            other.queues_[qi]
                            )
                        );
        }

    }

    // Forwarding Constructor
    template<class ...Args>
    StructureBasedInflowGenerator(
            bool insertVortonQueues,
            Args&&... addArgs
            )
        : InflowGeneratorBase<Face, FaceList, PointField>(
              std::forward<Args>(addArgs)... )
    {
        // set size of queues_ to the size of the patch
        queues_.setSize(this->size());

        // initialize all queues. 
        // if-condition necessary for avoiding inserting queues during mapping (reconstructPar and decomposePar),
        // as in the case of reconstructPar the fields UMean, R, L, etc. are not meaningful, due to mapping from 
        // a smaller field to bigger field.
        if (insertVortonQueues)
        {
            forAll(*this, fi)
            {
                queues_.set(
                            fi,
                            new vortonQueue<TurbulentStructure>(
                                this->localFaces()[fi],
                                this->localPoints(),
                                this->accessUMean()[fi],
                                this->accessR()[fi],
                                this->accessL()[fi],
                                this->accessVortonDensity()[fi]
                                )
                            );
            }

         }
         
    }

    // Member functions

    void readVortons(Istream& is)
    {
        forAll(*this, fi)
        {
            queues_[fi].read(is);
        }
    }

    Ostream& writeVortons(Ostream& os) const
    {
        forAll(*this, fi)
        {
            if (fi>0) os << endl;
            queues_[fi].write(os);
        }
        return os;
    }

    size_t nVortons() const
    {
        size_t n=0;
        for (auto& q: queues_)
            n+=q.size();
        return n;
    }

    void advance(scalar toTime)
    {
        this->updateFieldData(toTime); // updates the fields but not value of currentTime_

        label nBefore = nVortons();
        reduce(nBefore, sumOp<label>()); // total number of vortons of all queues across all processors

        for (auto& q: queues_)
        {
            q.advance(toTime - this->currentTime_); // currentTime_ is the time of the last update
        }
        label nAfter = nVortons();
        reduce(nAfter, sumOp<label>());

        this->updateCurrentTime(toTime); // updates the value of currentTime_

        Info<<"t="<<this->currentTime_<<": vortons before/after update: "<<nBefore<<"/"<<nAfter<<endl;
    }

    // calculate the velocity fluctuations produced by all TurbulentStructure's based on the current vortons
    // the updating (moving, refilling and deleting) of the vortons is done in advance()
    tmp<vectorField> fluctuation() const override
    {
        if (!globalPatch_.valid())
        {
            const_cast<StructureBasedInflowGenerator*>(this)
                -> globalPatch_.reset(
                    new globalPatch(
                        globalPatch::createGlobalPatch
                            <Face, FaceList, PointField>(
                            static_cast<const UniPrimitivePatch<Face, FaceList, PointField>&>(
                                *this ),
                            this->mesh_)(),
                        this->size()
                        )
                    );
        }

        vectorField gfluc(globalPatch_->size(), vector::zero);

        RecursiveApply<TurbulentStructure, globalPatch> apl(globalPatch_(), gfluc);

        labelList n_affected(nVortons(), 0);
        size_t j=0;

        forAll(queues_, lfi)
        {
            auto& q = queues_[lfi];
            for (const auto& vorton: q)
            {
              label gfi = globalPatch_->toGlobalFaceI(lfi); // global face index
              n_affected[j++] =
                      apl.apply
                      (
                          *vorton,
                          gfi,
                          this->accessCalibrationFactor()[lfi],
                          q.properties().influenceLength()
                      );
            }
        }
        Info<<"n_affected: min="<<gMin(n_affected)<<" / max="<<gMax(n_affected)<<" / avg="<<gAverage(n_affected)<<endl;

        // Make fluctuations global
        reduce(gfluc, sumOp<vectorField>());

        return globalPatch_->extractLocalFaceValues(gfluc);
    }

};

} // namespace Foam

#endif // FOAM_STRUCTUREBASEDINFLOWGENERATOR_H
