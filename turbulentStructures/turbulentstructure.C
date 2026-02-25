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
 * - Changed file ending from ".cpp" to ".C"
 * - Added comments
 * (Jonathan Schmitt <jonathan.schmitt@kit.edu) 
 * Date: 2025-07-16
 * 
 * =========================================================================
 * 
 */

#include "turbulentstructure.H"

namespace Foam
{

// ResolutionCriterions
// explanation of the edgeLength can be found in vortonqueue.H: edgeLength = vector(minL, avgL, maxL).
// The code relies on the integral length scale definition with integration limits -infinity and infinity

bool MaxTransversalResolvedByAverageEdge::operator()
(const vector& Lprincip, const vector& edgeLength) const
{
    return Lprincip.y() > edgeLength.y();
}

bool MaxTransversalResolvedByMaxEdge::operator()
(const vector& Lprincip, const vector& edgeLength) const
{
    return max(Lprincip.y(),Lprincip.z()) > edgeLength.z();
}

bool MaxLengthResolvedByMaxEdge::operator()
(const vector& Lprincip, const vector& edgeLength) const
{
    return cmptMax(Lprincip) > edgeLength.z();
}

// turbulentStructure
// Constructors
turbulentStructure::turbulentStructure(const point& p)
    : point(p)
{}

turbulentStructure::turbulentStructure(Istream &is)
{
    is >> point::x() >> point::y() >> point::z();
}

// Destructor
turbulentStructure::~turbulentStructure()
{}

// Member Function
// Write the position of the vorton
void turbulentStructure::write(Ostream &os) const
{
    os
            << point::x() << token::SPACE
            << point::y() << token::SPACE
            << point::z();
}


}
