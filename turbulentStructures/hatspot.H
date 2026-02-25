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
 * - Splitted code of original file hatspot.h into header and source file: hatspot.H and hatspot.C
 * - Moved the LundTransform function from vortonqueue.h/.cpp to this file
 * - Added comments
 * (Jonathan Schmitt <jonathan.schmitt@kit.edu) 
 * Date: 2025-07-16
 * 
 * =========================================================================
 * 
 */

/**
 * @file hatspot.H
 *
 * @brief Defines the hatspot class.
 * Class that provides a hat spot vorton, which is based on the description in the paper of Kroeger and Kornev (2018), 
 * which is said to be theoretically identical to the Synthetic Eddy Method (SEM) of Jarrin et al. (2006).
 * The class is derived from the abstract turbulentStructure class and provides the velocity fluctuation field at a given point produced by the vorton.
 * Additionally the Lund transformation is part of this file.
 * The code relies on the integral length scale definition with integration limits -infinity and infinity.
 * 
 * @details References:
    * \verbatim
        Kroeger, H. & Kornev, N. (2018).
        Generation of divergence free synthetic inflow turbulence with arbitrary anisotropy.
        Computers and Fluids, 165, 78-88.
        DOI:10.1016/j.compfluid.2018.01.018
        N. Jarrin, N., Benhamadouche, S.,Laurence, D., & Prosser, R. (2006).
        A synthetic-eddy-method for generating inflow conditions for large-eddy simulations.
        International Journal of Heat and Fluid Flow, 27, 585–593.
        DOI:10.1016/j.ijheatfluidflow.2006.02.006
    * \endverbatim
*/
 
#ifndef HATSPOT_H
#define HATSPOT_H

#include "turbulentstructure.H"
#include "RandomNumGen.H"

namespace Foam
{

tensor LundTransform(const symmTensor& R);

class hatSpot
    : public turbulentStructure
{
public:
    struct StaticVortonParameters
        : public turbulentStructure::StaticVortonParameters<MaxLengthResolvedByMaxEdge>
    {
        tensor Lund;
        vector e[3];

        StaticVortonParameters();

        StaticVortonParameters(
            const vector& umean,
            const symmTensor& r,
            const vector& l,
            scalar c,
            scalar faceArea,
            const vector& faceEdgeLength);

        scalar maxL() const;

        scalar influenceLength() const;
    };

private:
    const StaticVortonParameters& prop_;
    vector epsilon_;

public:
    hatSpot(const StaticVortonParameters& prop, const point& p);

    hatSpot(const StaticVortonParameters& prop, Istream& is);

    // compute fluctuation induced at x
    vector fluctuation(const point& p) const override;

    void write(Ostream& os) const override;
};

} // namespace Foam

#endif // HATSPOT_H
