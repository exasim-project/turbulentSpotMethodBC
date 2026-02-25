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
 * - Removed dependency on library armadillo and Insight CAE's linearalgebra files
 * - Removed struct NumericalAnisotropicVortonParametersComputer
 * - Added tag dispatching for the calculation of the length scales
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
 * @file anisotropicvorton.H
 * 
 * @brief Defines the classes and structs for describing anisotropic vortons of the turbulent spot method.
 * The template class anisotropicVorton< AnisotropicVortonParametersComputer > forms the core of the anisotropic vorton. 
 * The class is derived from the abstract class turbulentStructure.
 * The class has a data member props_ which type is the template argument AnisotropicVortonParametersComputer.
 * PseudoInverseAnisotropicVortonParametersComputer and AnalyticAnisotropicVortonParametersComputer are two structs 
 * that can be used as template argument for the anisotropicVorton class. They represent the vorton types L and R from the paper of Kroeger and Kornev (2018).
 * Both structs are derived from StaticAnisotropicParametersBase which provides the basic parameters for anisotropic vortons.
 * Additionally the struct Eigensystem is defined in this file which provides eigenvectors of a given symmTensor in order perform the coordinate transformation from the 
 * velocity fluctuation field formulated in the principal coordinate system to the laboratory coordinate system.
 * Important note: In contrast to the handling of the Reynolds-stresses, the integral length scales that are prescribed are not transformed,
 * as this is not possible due to the integration of the two-point autocovariance functions that prevents an easy transformation afterwards. Therefore the prescribed integral length scales
 * are actually the integral length scales of the principal coordinate system not of the laboratory coordinate system.
 * The integral length scales rely on the definition with the integration limits -infinity to +infinity. This is different to the paper of Kroeger and Kornev (2018) where the limits are 0 to +infinity,
 * but the formulas are changed accordingly.
 * 
 * @details Reference:
    * \verbatim
        Kroeger, H. & Kornev, N. (2018).
        Generation of divergence free synthetic inflow turbulence with arbitrary anisotropy.
        Computers and Fluids, 165, 78-88.
        DOI:10.1016/j.compfluid.2018.01.018
    * \endverbatim
 */

#ifndef ANISOTROPICVORTON_H
#define ANISOTROPICVORTON_H

#include "turbulentstructure.H"
#include "RandomNumGen.H"

#include "MatrixTools.H"
#include "QRMatrix.H"

namespace Foam
{

// Class anisotropicVorton< AnisotropicVortonParametersComputer >
template<class AnisotropicVortonParametersComputer>
class anisotropicVorton
        : public turbulentStructure
{
public:
    // Public Typedefs
    typedef AnisotropicVortonParametersComputer StaticVortonParameters;

private:
    // Data members
    const StaticVortonParameters& prop_;
    scalar epsilon_; // random scalar value between -1 and 1

public:
    // Constructors
    anisotropicVorton(const StaticVortonParameters& prop, const point& p)
        : turbulentStructure(p),
          prop_(prop),
          epsilon_( 2.0*(randNum() - 0.5) ) // -1 .. +1
    {}

    anisotropicVorton(const StaticVortonParameters& prop, Istream& is)
        : turbulentStructure(is),
          prop_(prop)
    {
        is >> epsilon_;
    }

    // Member functions

    // compute fluctuation of this vorton induced at position p
    vector fluctuation(const point& p) const override
    {
        vector delta_x = p - *this;

        // transform to principal coordinate system: (x,y,z) is in the principal coordinate system and delta_x is in the laboratory coordinate system
        scalar x = delta_x & prop_.e[0];
        scalar y = delta_x & prop_.e[1];
        scalar z = delta_x & prop_.e[2];

        if  (
             ( abs(x) < prop_.influenceLength()) &&
             ( abs(y) < prop_.influenceLength()) &&
             ( abs(z) < prop_.influenceLength())
             )
        {

            double sx2=prop_.sx*prop_.sx;
            double sy2=prop_.sy*prop_.sy;
            double sz2=prop_.sz*prop_.sz;
            double x2=x*x;
            double y2=y*y;
            double z2=z*z;

            // The second argument in transform is similar to Eqn. (13) from the paper, which is formulated in the principal coordinate system.
            // The difference to the Eqn. (13) is that additionally the random scalar epsilon_ is multiplied to the velocity fluctuation.
            // Through the transform function, the velocity fluctuation is rotated from the principal coordinate system to the inertial coordinate system.
            return  transform
            (
                tensor(prop_.e[0], prop_.e[1], prop_.e[2]).T(),
                epsilon_
                    * exp( -0.5 * (x2/sx2 + y2/sy2 + z2/sz2) )
                    * vector
                    (
                        y*z*( prop_.ry/sz2 - prop_.rz/sy2 ),
                        x*z*( prop_.rz/sx2 - prop_.rx/sz2 ),
                        x*y*( prop_.rx/sy2 - prop_.ry/sx2 )
                    )
            );
        }
        else
        {
            return pTraits<vector>::zero;
        }
    }

    void write(Ostream& os) const override
    {
        turbulentStructure::write(os);
        os
                << token::SPACE << epsilon_;
    }
};

// Struct Eigensystem
struct Eigensystem
        : public vector /* eigenvalues are stored in the vector base class */
{
    // Data member
    vector e_[3]; // storing of the eigenvectors

    // Constructors
    Eigensystem();
    Eigensystem(const symmTensor& t);
};

// Base struct for handeling parameters of anisotropic vortons
// Deriviations of this struct like PseudoInverseAnisotropicVortonParametersComputer and AnalyticAnisotropicVortonParametersComputer
// form specific anisotropic vortons
template<class ResolutionCriterion = MaxLengthResolvedByMaxEdge>
struct StaticAnisotropicParametersBase
        : public turbulentStructure::StaticVortonParameters<ResolutionCriterion>
{
    // Data members
    vector Rprincip; // eigenvalues of the Reynolds-stress tensor
    vector e[3]; // eigenvectors of the Reynolds-stress tensor
    scalar sx, sy, sz; // vorton length scales
    scalar rx, ry, rz; // vorton strength

    // Constructors
    StaticAnisotropicParametersBase()
        : turbulentStructure::StaticVortonParameters<ResolutionCriterion>()
    {}

    StaticAnisotropicParametersBase(
            const vector& umean,
            const symmTensor& r,
            const vector& l,
            scalar c,
            scalar faceArea,
            const vector& faceEdgeLength )
        : turbulentStructure::StaticVortonParameters<ResolutionCriterion>(
              umean, r, l, c,
              faceArea, faceEdgeLength )
    {
        Eigensystem es(r);
        Rprincip=es; // assign the eigenvalues of the Reynolds-stress tensor
        for (int i=0; i<3; ++i)
            e[i]=es.e_[i]; // assign the eigenvectors of the Reynolds-stress tensor
    }

    // Member functions
    scalar maxL() const
    {
        return 2.*sqrt(M_PI)*max(max(sx, sy), sz); // factor 2. due to integration limits -infinity to +infinity
    }

    scalar influenceLength() const
    {
        // is used for the distance between to queued vortons and is the maximum distance at which fluctuations are calculated 
        return maxL();
    }
};

// struct PseudoInverseAnisotropicVortonParametersComputer: Providing parameters for anisotropic vortons of type L
template<class ResolutionCriterion = MaxLengthResolvedByMaxEdge>
struct PseudoInverseAnisotropicVortonParametersComputer
: public StaticAnisotropicParametersBase<ResolutionCriterion>
{
    // Constructors
    PseudoInverseAnisotropicVortonParametersComputer()
        : StaticAnisotropicParametersBase<ResolutionCriterion>()
    {}

    PseudoInverseAnisotropicVortonParametersComputer(
            const vector& umean,
            const symmTensor& r,
            const vector& l,
            scalar c,
            scalar faceArea,
            const vector& faceEdgeLength )
        : StaticAnisotropicParametersBase<ResolutionCriterion>(
              umean, r, l, c,
              faceArea, faceEdgeLength )
    {
        // Copy the length scales passed by the user to L1, L2, L3; No modification of the length scales
        double
            L1 = this->L[0],
            L2 = this->L[1],
            L3 = this->L[2]
            ;

        // Copy the eigenvalues of the Reynolds-stress tensor to R1, R2, R3
        double
            R1 = std::max(this->Rprincip[0], 1e-3),
            R2 = std::max(1e-3*R1, std::min(this->Rprincip[1], 0.999*R1)),
            R3 = std::max(1e-3*R1, std::min(this->Rprincip[2], 0.999*R1));

        // Set the vorton length scales.
        // Formulas equal to those in the paper (Eqn. (32) - (34))
        // because L1, L2, L3 are here the prescribed length scales whichs definition have integration limits -infinity to +infinity. Therefore the here prescribed length scales are a factor of 2 bigger than in the paper.
        this->sx = L1/sqrt(M_PI)/2.;
        this->sy = L2/sqrt(M_PI)/2.;
        this->sz = L3/sqrt(M_PI)/2.;

        Pout<<"L1/L2/L3="<<L1<<"/"<<L2<<"/"<<L3<<endl;

        // calculating of the pseudo-inverse
        // rhs of Eqn. (36)
        vector rhs = vector(sqrt(R1), sqrt(R2), sqrt(R3));

            // Matrix M_L from Eqn. (35), but scaled. 
            // This variable is only used here to print the calculated Reynolds-stress diagonal components.
            tensor cM_tensor 
            (
                0.0,        L2 / L3,  -L3 / L2,
                L1 / L3,    0.0,      -L3 / L1,
                L1 / L2,    -L2 / L1, 0.0
            );
            cM_tensor *= sqrt( c / 96. ); // Scaling does not appear in the paper but basically just lets to scaled rx, ry, rz, which does not matter if the turbulent field is scaled to match the prescribed massflux.


        // Matrix M_L from Eqn. (35), but scaled. 
        // In contrast to cM_tensor this variable is actually used to determine the Moore-Penrose pseudo-inverse.
        // This approach is used in order to use pinv from MatrixTools not from tensor.
        scalarRectangularMatrix cM(3, 3);

        cM(0,0) = 0.0;        cM(0,1) =  L2 / L3;  cM(0,2) = -L3 / L2;
        cM(1,0) = L1 / L3;    cM(1,1) =  0.0;      cM(1,2) = -L3 / L1;
        cM(2,0) = L1 / L2;    cM(2,1) =  -L2 / L1; cM(2,2) = 0.0;
        cM *= sqrt( c / 96. ); // Scaling does not appear in the paper but basically just lets to scaled rx, ry, rz, which does not matter if the turbulent field is scaled to match the prescribed massflux.

        // Calculate the pseudo-inverse of cM, which is called M_L^+ in the paper (Eqn. (36)).
        scalarRectangularMatrix pinvCM = MatrixTools::pinv(cM);

        // Assign the result from the matrix to a tensor for easier handling.
        tensor pinvCM_tensor 
        (
            pinvCM(0,0), pinvCM(0,1), pinvCM(0,2),
            pinvCM(1,0), pinvCM(1,1), pinvCM(1,2),
            pinvCM(2,0), pinvCM(2,1), pinvCM(2,2)
        );

        // Evaluate the vorton strength based on Eqn (36) (except the differing scaling factor)
        vector rxryrz = pinvCM_tensor & rhs;

        // Assign the vorton strength to the vorton parameters.
        this->rx = rxryrz.x();
        this->ry = rxryrz.y();
        this->rz = rxryrz.z();
        
        Pout << "EVal: " << this->Rprincip << " EVec: "<<this->e[0]<<this->e[1]<<this->e[2] << endl;
        Pout << "si: " << this->sx<<" "<< this->sy<<" "<< this->sz <<" ri: " <<this->rx<<" "<<this->ry<<" "<<this->rz<<endl;
        Pout << "R: "<< cmptSqr(cM_tensor & rxryrz)<< endl;
        Pout << endl;

    }
};


// Tags to indicate which component of L to calculate
struct CalculateL1Tag {};
struct CalculateL2Tag {};
struct CalculateL3Tag {};

// functions for struct tag dispatching
inline void calculateL(
    CalculateL1Tag,
    scalar& L1, scalar& L2, scalar& L3,
    scalar R1, scalar R2, scalar R3
)
{
    L1 = L2*L3*sqrt(R1) / ( L2*sqrt(R3) + L3*sqrt(R2) );
}

inline void calculateL(
    CalculateL2Tag,
    scalar& L1, scalar& L2, scalar& L3,
    scalar R1, scalar R2, scalar R3
)
{
    L2 = L1*L3*sqrt(R2) / ( L3*sqrt(R1) + L1*sqrt(R3) ); // Eqn. (21) 
}

inline void calculateL(
    CalculateL3Tag,
    scalar& L1, scalar& L2, scalar& L3,
    scalar R1, scalar R2, scalar R3
)
{
    L3 = L1*L2 * sqrt(R3) / ( L2*sqrt(R1) + L1*sqrt(R2) );
}

// struct AnalyticAnisotropicVortonParametersComputer: Providing parameters for anisotropic vortons of type R
template<class ResolutionCriterion = MaxLengthResolvedByMaxEdge, class LCalculationStrategy = CalculateL2Tag>
struct AnalyticAnisotropicVortonParametersComputer
: public StaticAnisotropicParametersBase<ResolutionCriterion>
{
    // Constructors
    AnalyticAnisotropicVortonParametersComputer()
        : StaticAnisotropicParametersBase<ResolutionCriterion>()
    {}

    AnalyticAnisotropicVortonParametersComputer(
            const vector& umean,
            const symmTensor& r,
            const vector& l,
            scalar c,
            scalar faceArea,
            const vector& faceEdgeLength )
        : StaticAnisotropicParametersBase<ResolutionCriterion>(
              umean, r, l, c,
              faceArea, faceEdgeLength )
    {
        // Copy the length scales passed by the user to L1, L2, L3
        double
            L1 = this->L[0],
            L2 = this->L[1],
            L3 = this->L[2];

        // Copy the eigenvalues of the Reynolds-stress tensor to R1, R2, R3
        double
            R1 = std::max(this->Rprincip[0], 1e-3),
            R2 = std::max(1e-3*R1, std::min(this->Rprincip[1], 0.999*R1)),
            R3 = std::max(1e-3*R1, std::min(this->Rprincip[2], 0.999*R1));


        // Modify the lengthscale that was selcted with LCalculationStrategy: L1 or L2 or L3
        calculateL(LCalculationStrategy{}, L1, L2, L3, R1, R2, R3);

        Pout<<"L1/L2/L3="<<L1<<"/"<<L2<<"/"<<L3<<endl;
        
        // Set the vortex strength.
        // Formulas do not correspond to those in the example in the paper (Eqn. (26) - (28)).
        // In contrast here rz is enforced to be zero. Then rx and ry are calculated from solving the system of equations (Eqn. (20)), 
        // The c in (20) does not correspond to the c in the following formulas, which is defined in Eqn. (22). 
        // The amplitude of rx and ry are different from the paper, which should not be a problem if the velocity fluctuations are scaled to match the massflux.
        this->rz=0.0; // is enforced.   
        this->rx=-4.*sqrt(6.)*L3*sqrt(R2)/L1/sqrt(c); 
        this->ry=-4.*sqrt(6.)*(L1*L3*sqrt(R2)-L1*L2*sqrt(R3))/pow(L2,2)/sqrt(c);

        // Set the vorton length scales.
        // Formulas equal to those in the paper (Eqn. (32) - (34))
        // because L1, L2, L3 are here the prescribed length scales whichs definition have integration limits -infinity to +infinity. Therefore the here prescribed length scales are a factor of 2 bigger than in the paper.
        this->sx=L1/sqrt(M_PI)/2.;
        this->sy=L2/sqrt(M_PI)/2.;
        this->sz=L3/sqrt(M_PI)/2.;
        
        // Recalculate delta with the modified length scales
        if (this->enabled)
        {
            this->L = 2.*sqrt(M_PI)*vector(this->sx, this->sy, this->sz);

            this->delta = pow(2.*sqrt(M_PI),3)*this->sx*this->sy*this->sz
                    /
                    ( c * faceArea ); 
                    // Similar to Eqn. (24) but in the paper the integral length scale definition relies on the limits 0 to +infinity, 
                    // so the delta here is 8 times larger than in the paper. Kroeger and Kornev (2018) state that c will not influence the statistics. Therefore the factor 8 should not matter.
        }
    }
};


}


#endif // ANISOTROPICVORTON_H
