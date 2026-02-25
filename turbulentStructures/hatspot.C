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
 * (Jonathan Schmitt <jonathan.schmitt@kit.edu) 
 * Date: 2025-07-16
 * 
 * =========================================================================
 * 
 */

#include "hatspot.H"

namespace Foam
{
// Lund Transform for considering anisotropy of the Reynolds stress tensor
tensor LundTransform(const symmTensor& R)
{
    if (R.xx()<0. || R.yy()<0. || R.zz()<0.)
    {
        FatalErrorIn("tensor LundTransform(const symmTensor& R)")
                <<"all diagonal elements of the Reynolds stress tensor are expected to be positve."<<endl
                <<" Got: R="<<R<<endl
               <<abort(FatalError);
    }
    tensor LT = tensor::zero;
    LT.xx()=sqrt(R.xx());
    LT.yx()=R.xy()/(SMALL+LT.xx());

    scalar rad1=R.yy()-sqr(LT.yx());
    if (rad1<0.)
    {
        FatalErrorIn("tensor LundTransform(const symmTensor& R)")
                <<"error: radicand in Lyy expression negative"<<endl
                <<" Input: R="<<R<<endl
               <<abort(FatalError);
    }
    LT.yy()=sqrt(rad1);

    LT.zx()=R.xz()/(SMALL+LT.xx());
    LT.zy()=(R.yz() - LT.yx()*LT.zx() )/(SMALL+LT.yy());

    scalar rad2=R.zz() - sqr(LT.zx()) - sqr(LT.zy());
    if (rad2<0.)
    {
        FatalErrorIn("tensor LundTransform(const symmTensor& R)")
                <<"error: radicand in Lzz expression negative"<<endl
                <<" Input: R="<<R<<endl
               <<abort(FatalError);
    }
    LT.zz()=sqrt(rad2);

    return LT;
}


// hatSpot 
hatSpot::StaticVortonParameters::StaticVortonParameters()
    : turbulentStructure::StaticVortonParameters<MaxLengthResolvedByMaxEdge>()
{}

hatSpot::StaticVortonParameters::StaticVortonParameters(
    const vector& umean,
    const symmTensor& r,
    const vector& l,
    scalar c,
    scalar faceArea,
    const vector& faceEdgeLength )
    : turbulentStructure::StaticVortonParameters<MaxLengthResolvedByMaxEdge>(
          umean, r, l, c,
          faceArea, faceEdgeLength )
{
    Lund = LundTransform(r)
            / sqrt( c / 81. );
    e[0]=vector(1,0,0);
    e[1]=vector(0,1,0);
    e[2]=vector(0,0,1);
}

scalar hatSpot::StaticVortonParameters::maxL() const
{
    return cmptMax(L);
}

scalar hatSpot::StaticVortonParameters::influenceLength() const
{
    return maxL();
}


// hatSpot class member function definitions
hatSpot::hatSpot(const StaticVortonParameters& prop, const point& p)
    : turbulentStructure(p),
      prop_(prop),
      epsilon_(
          2.0*(randNum() - 0.5),
          2.0*(randNum() - 0.5),
          2.0*(randNum() - 0.5)
          )
{}

hatSpot::hatSpot(const StaticVortonParameters& prop, Istream& is)
    : turbulentStructure(is),
      prop_(prop)
{
    is >> epsilon_.x() >> epsilon_.y() >> epsilon_.z();
}

vector hatSpot::fluctuation(const point& p) const
{
    vector delta_x = p - *this;
    scalar x = abs(delta_x & prop_.e[0]);
    scalar y = abs(delta_x & prop_.e[1]);
    scalar z = abs(delta_x & prop_.e[2]);

    if  (
            (x  < (prop_.L[0] / 2.0)) &&
            (y  < (prop_.L[1] / 2.0)) &&
            (z  < (prop_.L[2] / 2.0))
            )
    {

        vector uprime = cmptMultiply(epsilon_,

                (1.0 - 2.0*x/prop_.L[0] )
                *(1.0 - 2.0*y/prop_.L[1] )
                *(1.0 - 2.0*z/prop_.L[2] )
                * pTraits<vector>::one

                );

        return prop_.Lund & uprime;
    }
    else
    {
        return pTraits<vector>::zero;
    }
}

void hatSpot::write(Ostream& os) const
{
    turbulentStructure::write(os);
    os
            << token::SPACE << epsilon_.x()
            << token::SPACE << epsilon_.y()
            << token::SPACE << epsilon_.z();
}

} // namespace Foam
