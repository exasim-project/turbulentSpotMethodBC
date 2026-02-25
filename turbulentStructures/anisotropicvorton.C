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
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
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
 * - Removed dependency on library armadillo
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

#include "anisotropicvorton.H"

namespace Foam
{
// Struct Eigensystem
// Constructors
Eigensystem::Eigensystem()
{}

Eigensystem::Eigensystem(const symmTensor& t)
{
    // compute eigenvalues and eigenvectors
    Foam::vector eigenval = Foam::eigenValues(t);
    std::sort(eigenval.begin(), eigenval.end(), std::greater<double>()); // descending order in order to match with armadillo
    Foam::tensor eigenmat = Foam::eigenVectors(t, eigenval); // eigenvectors appear in the same order as eigenvalues and are normalized;
    // the vectors are stored in the rows of the tensor  

    // assign eigenvalue to struct Eigensystem (derived from vector)
    (*this)[0]=eigenval.x();
    (*this)[1]=eigenval.y();
    (*this)[2]=eigenval.z();

    // assign eigenvectors
    e_[0] = vector(eigenmat.xx(), eigenmat.xy(), eigenmat.xz());
    e_[1] = vector(eigenmat.yx(), eigenmat.yy(), eigenmat.yz());
    e_[2] = vector(eigenmat.zx(), eigenmat.zy(), eigenmat.zz());

    // // ensure right hand system. This is for the anisotropic vorton not needed  due to the random scalar epsilon but is applied anyway
    if (det(eigenmat)<0)
    {
        e_[2] *= -1.0;
    }

}

};
