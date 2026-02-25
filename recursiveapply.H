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
 * @file recursiveapply.H
 * 
 * @brief Defines the RecursiveApply<TurbulentStructure, PatchType, Type> class.
 * Class that provides a recursive function that adds the fluctuation produced by a single vorton 
 * to all faces that are within a distance Lmax from that vorton.
 * 
 * @details The member function apply(...) starts the recursive function RecursiveApply(...) and 
 * returns the number of faces that are influenced by that vorton. Per default the fluctuation function is set to
 * &TurbulentStructure::fluctuation, meaning that the Turbulentstructure has to provide a function fluctuation(const vector& x) const.
 */

#ifndef RECURSIVEAPPLY_H
#define RECURSIVEAPPLY_H

#include "point.H"
#include "Field.H"
#include "HashSet.H"

namespace Foam
{


template<class TurbulentStructure, class PatchType, class Type=Foam::vector>
class RecursiveApply
{
public:
    typedef Type (TurbulentStructure::*FluctuationFunctionPtr)(const vector& x) const;

protected:
  // Data Members
  const PatchType& patch_;
  Field<Type>& fluctuations_;
  FluctuationFunctionPtr func_;

public:
  // Constructor
  RecursiveApply
  (
    const PatchType& patch,
    Field<Type>& fluctuations,
    FluctuationFunctionPtr func = &TurbulentStructure::fluctuation
  )
  : patch_(patch),
    fluctuations_(fluctuations),
    func_(func)
  {
  }

  //Member Functions
protected:

  // Recursive function that adds the contribution of the fluctuation produced of the current vorton v to all faces that 
  // are within a distance Lmax from the vorton. 
  // The faces that are influenced by the single vorton, are determined by the recursive function recursiveApply 
  void recursiveApply
  (
    const TurbulentStructure& v,
    label faceI,
    labelHashSet& visited,
    label depth,
    scalar scaleFactor,
    scalar Lmax
  )
  {
    depth++;
    if (faceI<0) return;

    // calculate the velocity fluctuation u produced by the vorton v at the face with index faceI, which is at position x
    point x = patch_.faceCentres()[faceI];
    Type u = (v.*func_)(x);

      // // alternative way to get the fluctuation u:
      // vector u = v.fluctuation(patch_.faceCentres()[faceI]);

    if (mag(v - x)<Lmax)
    {
      fluctuations_[faceI] += u * scaleFactor;
      visited.insert(faceI);

      labelList lneigh=patch_.faceFaces()[faceI];

      // visit local neighbours
      forAll(lneigh, j)
      {
        label nfi=lneigh[j];
        if (!visited.found(nfi))
        {
            recursiveApply(v, nfi, visited, depth, scaleFactor, Lmax);
        }
      }
    }
  }

public:
  // Starting the recursive function RecursiveApply for the current vorton v beginning at the face with index startfaceI
  // Returns the number of faces that are influenced by that vorton v
  label apply
  (
    const TurbulentStructure& v,
    label startfaceI,
    scalar scaleFactor,
    scalar Lmax
  )
  {
    labelHashSet visited;
    recursiveApply(v, startfaceI, visited, 0, scaleFactor, Lmax);
    return visited.size();
  }

};

}

#endif // RECURSIVEAPPLY_H
