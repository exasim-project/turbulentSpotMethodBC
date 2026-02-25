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
 * - Removed dependency on library boost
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
 * @file vortonqueue.H
 * 
 * @brief Defines the vortonQueue<TurbulentStructure> class.
 * Object of this class represents a queue of vortons of type TurbulentStructure. 
 * The class takes care of the vorton queue management, i.e. adding, removing and moving vortons.
 * All vortons of the queue are of the same type TurbulentStructure.
 * 
 * @details The vortonqueue is derived from std::deque<T> and depends on several classes from the standard library.
 */


 
#ifndef FOAM_VORTONQUEUE_H
#define FOAM_VORTONQUEUE_H

#include <deque>
#include <functional>
#include <memory>

#include "fvCFD.H"

#include "RandomNumGen.H" // for stdrandNum and randNum
#include <random> // for std::discrete_distribution<>

namespace Foam {


template<class TurbulentStructure>
class vortonQueue
        : public std::deque<std::shared_ptr<TurbulentStructure> >
{
    // Data members
public:
    typedef std::shared_ptr<TurbulentStructure> TurbulentStructurePtr;

private:
    const face& face_;
    const pointField& points_;
    point basePoint_;

    typename TurbulentStructure::StaticVortonParameters vprops_;

public:
    // Constructor
    vortonQueue(
            const face& face,
            const pointField& points,
            const vector& UMean,
            const symmTensor& R,
            const vector& L,
            scalar c
            )
        : face_(face),
          points_(points),
          basePoint_( face_.centre(points_) ), // moving towards inside, normal pointing outside
          vprops_( UMean, R, L, c,
                   face_.mag(points_), edgeLength() )
    {}

    // Copy Constructor
    vortonQueue(
            const vortonQueue& o
            )
        :   std::deque<std::shared_ptr<TurbulentStructure>>(o),
            face_(o.face_),
            points_(o.points_),
            basePoint_( o.basePoint_ ), // moving towards inside, normal pointing outside
            vprops_( o.vprops_ )
    {
    }

    // Member functions
private:
    TurbulentStructurePtr createVorton( const point& p)
    {
        return std::make_shared<TurbulentStructure>(vprops_, p);
    }

    void moveVortons(scalar deltaT)
    {
        for (auto& v: *this)
        {
            (*v) += vprops_.UMean * deltaT;
        }
    }

    vector randomLateralDisplacement() const
    {

        label triI;
        scalar u = randNum(),
               v = randNum();

        faceList tris(face_.nTriangles());
        {
            label tril=0;
            face_.triangles(points_, tril, tris); // split face into triangles

            scalar A_tot=0.0;
            std::vector<double> A_f;
            forAll(tris, ti)
            {
              scalar A=tris[ti].mag(points_);
              A_tot+=A;
              A_f.push_back(A);
            }
            forAll(tris, ti)
            {
              A_f[ti]/=A_tot;
            }

            // setup discrete random generator with area-weighted probability
            std::discrete_distribution<> tri_selector(A_f.begin(), A_f.end());
            triI = tri_selector(stdrandNum); // std random number generator (stdrandNum) was created in RandomNumGen.H once
        }
        const face& t = tris[triI];

        vector a = points_[t[1]] - points_[t[0]];
        vector b = points_[t[2]] - points_[t[0]];
        if ( (u+v) > 1. )
        {
            u = 1.-u;
            v = 1.-v;
        }
        return
                points_[t[0]] + u*a + v*b
                - basePoint_;
    }


    /**
     * @brief fillDistance
     * @param dist
     * negative value: fill upstream
     * @param nmin
     * insert at least nmin new vortons
     */
    void fillDistance(scalar dist, label nmin=0)
    {
        if (this->size()==0)
        {
            this->reset();
        }


        std::function<typename vortonQueue::const_reference(void)> lastVorton;
        std::function<void(typename vortonQueue::value_type&&)> appendVorton;
        std::function<bool()> lastVortonTooClose;

        if (dist<0.)
        {
            lastVorton = std::bind(
                        static_cast<typename vortonQueue::const_reference (vortonQueue::*)() const>(
                            &vortonQueue::front ),
                        this );
            appendVorton = std::bind(
                        static_cast<void (vortonQueue::*)(const typename vortonQueue::value_type&)>(
                            &vortonQueue::push_front ),
                        this,
                        std::placeholders::_1);
            lastVortonTooClose = [&]() {
                return ( ((*lastVorton() - basePoint_)&vprops_.motionDirection) < -dist );
            };
        }
        else
        {
            lastVorton = std::bind(
                        static_cast<typename vortonQueue::const_reference (vortonQueue::*)() const>(
                            &vortonQueue::back),
                        this );
            appendVorton = std::bind(
                        static_cast<void (vortonQueue::*)(const typename vortonQueue::value_type&)>(
                            &vortonQueue::push_back ),
                        this,
                        std::placeholders::_1 );
            lastVortonTooClose = [&]() {
                return ( -((*lastVorton() - basePoint_)&vprops_.motionDirection) < dist );
            };
        }

        for (label nAdded=0; lastVortonTooClose()||(nAdded < nmin); ++nAdded )
        {
            vector lastVortonDistance = *lastVorton() - basePoint_;

            lastVortonDistance = (lastVortonDistance & vprops_.motionDirection) * vprops_.motionDirection;

            // Append a new vorton statistically averaged at the distance 1.0*dist (to the last vorton) in the opposite direction of motion direction. Factor 1.0 as the average of 2.0*randNum() is 1.0.  
            appendVorton( createVorton(
                        basePoint_
                        + lastVortonDistance
                        + 2.*randNum()*std::copysign( vprops_.delta, -dist )*vprops_.motionDirection
                        + randomLateralDisplacement() ) );
        }
    }


    void removeDistantVortons()
    {
        if (this->size()>0)
        {
            while ( ( (*this->front() - basePoint_)&vprops_.motionDirection ) > vprops_.maxL() )
            {
                if (this->size()==1)
                {
                    // about to remove last vorton,
                    // insert one upstream to maintain chain
                    fillDistance( vprops_.maxL(), 1 );
                    this->pop_front();
                    break;
                }
                this->pop_front();
            }
        }
    }

public:

    vector edgeLength() const
    {
        scalar minL=GREAT;
        scalar avgL=0.0;
        scalar maxL=-GREAT;
        const auto& el = face_.edges();
        forAll(el, ei)
        {
            scalar l=el[ei].mag(points_);
            minL = min(minL, l);
            avgL += l;
            maxL = max(maxL, l);
        }
        return vector(
                    minL,
                    avgL / scalar(el.size()),
                    maxL
                    );
    }

    void reset()
    {
        // remove all
        std::deque<TurbulentStructurePtr> empty;
        std::swap( *this, empty );

        if (vprops_)
        {   // will be excuted only if the variable enabled of the StaticVortonParameters is set to true

            // insert first vorton statistically averaged at the position of face center ( = basePoint_)
            this->push_back(
                        createVorton(
                            basePoint_
                            + 2.*(randNum()-0.5)*vprops_.delta*vprops_.motionDirection
                            )
                        );

            fillDistance( -vprops_.influenceLength() ); // upstream
            fillDistance( vprops_.influenceLength() ); // downstream
        }
    }


    void setProperties(
            const vector& UMean,
            const symmTensor& R,
            const vector& L,
            scalar c
            )
    {
        vprops_ = TurbulentStructure::StaticVortonParameters(
                    UMean, R, L, c,
                    face_.mag(points_), edgeLength() );
    }


    const typename TurbulentStructure::StaticVortonParameters& properties() const
    {
        return vprops_;
    }


    void advance(scalar deltaT)
    {
        moveVortons(deltaT);

        if (vprops_)
        {   // will be excuted only if the variable enabled of the StaticVortonParameters is set to true

            fillDistance( vprops_.influenceLength() );
        }

        removeDistantVortons();
    }


    autoPtr<vortonQueue> clone() const
    {
        return autoPtr<vortonQueue>(new vortonQueue(*this) );
    }


    void read(Istream& is)
    {
        label n;
        is >> n;
        for (label j=0; j<n; ++j)
        {
            this->push_back( std::make_shared<TurbulentStructure>(vprops_, is) );
        }
    }


    void write(Ostream& os) const
    {
        label size = this->std::deque<std::shared_ptr<TurbulentStructure> >::size();
        os << size;
        for (auto i=this->begin(); i!=this->end(); ++i)
        {
            os << token::SPACE;
            (*i)->write(os);
        }
    }
};

} // namespace Foam

#endif // FOAM_VORTONQUEUE_H
