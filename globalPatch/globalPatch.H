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
 * - Substituted macros, added comments, and removed unused code 
 * (Jonathan Schmitt <jonathan.schmitt@kit.edu) 
 * Date: 2025-07-16
 *
 * =========================================================================
 * 
 */

/**
 * @file globalPatch.H
 * 
 * @brief Defines the globalPatch class.
 * Class derived from PrimitivePatch which is for handeling global patches, which is especially needed for parallel computing, 
 * when the patch is distributed over multiple processors.
 * 
 * @details For the TSM-boundary condition this class is needed in the member function fluctuation() of structureBasedInflowGenerator.
 */

#ifndef globalPatch_H
#define globalPatch_H

#include "fixedValueFvPatchFields.H"

#include "SLList.H"
#include "Switch.H"
#include "ListListOps.H"
#include "PstreamReduceOps.H"
#include "Tuple2.H"

#include "indexedOctree.H"
#include "treeDataPoint.H"
#include "treeDataFace.H"

#include "PatchTools.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// type alias
template
<
    class Face,
    template<class> class FaceList,
    class PointField
>
using UniPrimitivePatch = PrimitivePatch<FaceList<Face>, PointField>;


// class globalPatch
class globalPatch
: public UniPrimitivePatch<face, List, pointField>
{
  // Data members
  labelList procOfs_;
  label nfaces_;

public:
  // Constructors
  globalPatch(
          const UniPrimitivePatch<face, List, pointField>& patch,
          label localPatchSize )
  : UniPrimitivePatch<face, List, pointField>(patch),
    procOfs_(Pstream::nProcs(), -1)
  {
    labelList nfaces(Pstream::nProcs());
    nfaces[Pstream::myProcNo()]=localPatchSize;

    Pstream::gatherList(nfaces);
    Pstream::scatterList(nfaces);

    procOfs_[0]=0;
    nfaces_=nfaces[0];
    for(label j=1; j<Pstream::nProcs(); j++)
    {
      nfaces_+=nfaces[j];
      procOfs_[j]=procOfs_[j-1] + nfaces[j-1];
    }
  }

  // Member functions
  template
  <
      class Face,
      template<class> class FaceList,
      class PointField
  >
  static autoPtr<UniPrimitivePatch<face, List, pointField> > createGlobalPatch(
          const UniPrimitivePatch<Face, FaceList, PointField>& patch,
          const polyMesh* mesh
          )
  {
      autoPtr<UniPrimitivePatch<face, List, pointField> > result;

      if (mesh)
      {

          IOobject addrHeader
                  (
                      "pointProcAddressing",
                      mesh->facesInstance()/mesh->meshSubDir,
                      *mesh,
                      IOobject::MUST_READ
                      );

          if (addrHeader.typeHeaderOk<labelIOList>())
          {
              // There is a pointProcAddressing file so use it to get labels
              // on the original mesh
              labelIOList gpi(addrHeader);

              typedef Tuple2<point,label> piTuple;
              typedef HashTable<piTuple,label,Foam::Hash<label> > pointHashTable;

              pointHashTable usedGlobalPts;
              forAll(patch.localPoints(), lpI)
              {
                  label gpt=gpi[patch.meshPoints()[lpI]];
                  usedGlobalPts.insert( gpt, piTuple(patch.localPoints()[lpI], -1) );
              }

              Pstream::mapCombineGather(usedGlobalPts, eqOp<piTuple>());

              if (Pstream::master())
              {
                  label idx=0;
                  forAllIter(pointHashTable, usedGlobalPts, pi)
                  {
                      pi().second()=idx++;
                  }
              }

              Pstream::broadcast(usedGlobalPts);

              pointField globalPoints(usedGlobalPts.size());
              forAllIter(pointHashTable, usedGlobalPts, pi)
              {
                  globalPoints[pi().second()] = pi().first();
              }

              List<faceList> allfaces(Pstream::nProcs());
              faceList& myfaces=allfaces[Pstream::myProcNo()];
              myfaces.resize(patch.size());

              forAll(patch, fI)
              {
                  const face& f = patch[fI];
                  face gf(f.size());
                  forAll(gf, vI)
                  {
                      gf[vI] = usedGlobalPts[ gpi[ f[vI] ] ].second();
                  }
                  myfaces[fI]=gf;
              }

              Pstream::gatherList(allfaces);
              Pstream::scatterList(allfaces);

              faceList globalFaces =
                      ListListOps::combine<faceList>
                      (
                          allfaces, accessOp<faceList>()
                          );

              result.reset
                      (
                          new UniPrimitivePatch<face, List, pointField>(
                              globalFaces, globalPoints )
                          );

              return result;
          }
      }

      result.reset
              (
                  new UniPrimitivePatch<face, List, pointField>(
                      patch.localFaces(), patch.localPoints() )
                  );
      return result;
  }


  inline label toGlobalFaceI(const label& localFaceI) const
  {
    return procOfs_[Pstream::myProcNo()] + localFaceI;
  }
  

  template<class T>
  tmp< Field<T> > extractLocalFaceValues(const Field<T>& gfield) const
  {
    label pi=Pstream::myProcNo();
    label startI=procOfs_[pi];
    label endI=gfield.size()-1;
    if (pi<Pstream::nProcs()-1)
      endI=procOfs_[pi+1]-1;
    
    tmp<Field<T> > tres(new Field<T>(endI-startI+1));
    Field<T>& res=tres.ref();
    
    label j=0;
    for(label i=startI; i<=endI; i++)
    {
      res[j++]=gfield[i];
    }
    
    return tres;
  }
  

  template<class T>
  void insertLocalFaceValues(const Field<T>& lfield, Field<T>& gfield) const
  {
    label pi=Pstream::myProcNo();
    
    label startI=procOfs_[pi];
    label endI=nfaces_-1;
    if (pi<Pstream::nProcs()-1)
      endI=procOfs_[pi+1]-1;
    
    label j=0;
    for(label i=startI; i<=endI; i++)
    {
      gfield[i]=lfield[j++];
    }
  }
  
};


}
#endif
