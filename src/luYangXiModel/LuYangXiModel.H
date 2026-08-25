/*---------------------------------------------------------------------------*\\
  Lu-Yang turbulent burning velocity model for OpenFOAM 7 XiFoam.
\\*---------------------------------------------------------------------------*/

#ifndef LuYangXiModel_H
#define LuYangXiModel_H

#include "List.H"
#include "Tuple2.H"
#include "dictionary.H"

namespace Foam
{

class LuYangXiModel
{
    scalar sL0_;
    scalar deltaL0_;
    scalar integralLengthScale_;
    scalar lewisNumber_;
    scalar rhoUnburnt_;
    scalar rhoBurnt_;
    scalar pRef_;
    scalar A_;
    scalar B_;
    scalar TInf_;
    List<Tuple2<scalar, scalar>> i0Table_;

    scalar interpolateI0(const scalar coordinate) const;
    void validate() const;

public:

    explicit LuYangXiModel(const dictionary& dict);

    scalar stretchFactor
    (
        const scalar K,
        const scalar pressure
    ) const;

    scalar turbulentBurningVelocity
    (
        const scalar uPrime,
        const scalar nu,
        const scalar pressure
    ) const;

    scalar xi
    (
        const scalar turbulentSpeed,
        const scalar laminarSpeed
    ) const;

    scalar sL0() const { return sL0_; }
};

}

#endif

