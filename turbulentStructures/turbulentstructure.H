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
 * - Added comments
 * (Jonathan Schmitt <jonathan.schmitt@kit.edu) 
 * Date: 2025-07-16
 * 
 * =========================================================================
 * 
 */

/**
 * @file turbulentstructure.H
 * 
 * @brief Defines the turbulentStructure class.
 * Class that is derived from point. The templated struct StaticVortonParameters<ResolutionCriterion>, is defined inside
 * the class which makes StaticVortonParameters a nested struct.
 * Possible ResolutionCriterion's are definded in this file as well: 
 * MaxTransversalResolvedByAverageEdge, MaxTransversalResolvedByMaxEdge, MaxLengthResolvedByMaxEdge.
 * 
 * @details Class serves as a base class for specific turbulentStructures like hatspot or anisotropicvorton.
 */

#ifndef TURBULENTSTRUCTURE_H
#define TURBULENTSTRUCTURE_H

#include "point.H"
#include "symmTensor.H"
#include "mag.H"


namespace Foam
{

// ResolutionCriterions
class MaxTransversalResolvedByAverageEdge
{
public:
    bool operator()(const vector& Lprincip, const vector& edgeLength) const;
};

class MaxTransversalResolvedByMaxEdge
{
public:
    bool operator()(const vector& Lprincip, const vector& edgeLength) const;
};

class MaxLengthResolvedByMaxEdge
{
public:
    bool operator()(const vector& Lprincip, const vector& edgeLength) const;
};


// turbulentStructure
class turbulentStructure
        : public point
{
public:

    // nested type
    template<class ResolutionCriterion>
    struct StaticVortonParameters
    {
        vector UMean;
        vector L; // The code relies on the integral length scale definition with integration limits -infinity and infinity
        scalar c;
        vector motionDirection;
    
        bool enabled;

        scalar delta; // average distance between subsequent vortons

        StaticVortonParameters()
            : enabled(false)
        {}

        StaticVortonParameters(
                const vector& umean,
                const symmTensor& r,
                const vector& l,
                scalar _c,
                scalar faceArea,
                const vector& faceEdgeLength
                )
            : UMean(umean),
              L(l),
              c(_c),
              enabled(true)
        {
            if ( faceArea<SMALL )
            {
                enabled=false;
            }
            if ( !ResolutionCriterion()(L, faceEdgeLength))
            {
                enabled=false;
            }
            if ( 0.5*tr(r) < 0.001 * 0.5*(umean&umean) )
            {
                enabled=false;
            }
            if ( UMean.mag() < 0.001 )
            {
                enabled=false;
            }

            if (enabled)
            {
                delta = L.x()*L.y()*L.z()
                    /
                    ( c * faceArea );

                motionDirection = UMean/UMean.mag();
            }
        }

        operator bool() const
        {
            return enabled;
        }

    };

public:
    // Constructors
    turbulentStructure(const point& p);
    turbulentStructure(Istream& is);

    // Destructor
    virtual ~turbulentStructure();

    // Member Function
    virtual vector fluctuation(const point& p) const =0;
    virtual void write(Ostream& os) const;
};


}

#endif // TURBULENTSTRUCTURE_H
