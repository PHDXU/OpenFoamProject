#include "LuYangXiModel.H"
#include "error.H"
#include "mathematicalConstants.H"

namespace Foam
{

LuYangXiModel::LuYangXiModel(const dictionary& dict)
:
    sL0_(readScalar(dict.lookup("sL0"))),
    deltaL0_(readScalar(dict.lookup("deltaL0"))),
    integralLengthScale_(readScalar(dict.lookup("integralLengthScale"))),
    lewisNumber_(readScalar(dict.lookup("LewisNumber"))),
    rhoUnburnt_(readScalar(dict.lookup("rhoUnburnt"))),
    rhoBurnt_(readScalar(dict.lookup("rhoBurnt"))),
    pRef_(dict.lookupOrDefault<scalar>("pRef", 101325.0)),
    A_(dict.lookupOrDefault<scalar>("A", 0.317)),
    B_(dict.lookupOrDefault<scalar>("B", 0.033)),
    TInf_(dict.lookupOrDefault<scalar>("TInf", 5.5)),
    i0Table_()
{
    dict.lookup("I0Table") >> i0Table_;
    validate();
}


void LuYangXiModel::validate() const
{
    if
    (
        sL0_ <= 0
     || deltaL0_ <= 0
     || integralLengthScale_ <= 0
     || lewisNumber_ <= 0
     || rhoUnburnt_ <= 0
     || rhoBurnt_ <= 0
     || rhoBurnt_ >= rhoUnburnt_
     || pRef_ <= 0
     || TInf_ <= 0
     || i0Table_.size() < 2
    )
    {
        FatalErrorInFunction
            << "Lu-Yang model parameters must be positive, with "
               "rhoBurnt < rhoUnburnt and at least two I0Table points"
            << exit(FatalIOError);
    }

    for (label i = 1; i < i0Table_.size(); ++i)
    {
        if (i0Table_[i].first() <= i0Table_[i - 1].first())
        {
            FatalErrorInFunction
                << "I0Table coordinates must be strictly increasing"
                << exit(FatalIOError);
        }
    }
}


scalar LuYangXiModel::interpolateI0(const scalar coordinate) const
{
    if
    (
        coordinate < i0Table_.first().first()
     || coordinate > i0Table_.last().first()
    )
    {
        FatalErrorInFunction
            << "I0Table does not cover coordinate " << coordinate
            << " (range " << i0Table_.first().first() << " to "
            << i0Table_.last().first() << ')'
            << exit(FatalError);
    }

    for (label i = 1; i < i0Table_.size(); ++i)
    {
        const scalar x0 = i0Table_[i - 1].first();
        const scalar y0 = i0Table_[i - 1].second();
        const scalar x1 = i0Table_[i].first();
        const scalar y1 = i0Table_[i].second();

        if (coordinate <= x1)
        {
            return y0 + (coordinate - x0)*(y1 - y0)/(x1 - x0);
        }
    }

    return i0Table_.last().second();
}


scalar LuYangXiModel::stretchFactor
(
    const scalar K,
    const scalar pressure
) const
{
    if (K < 0 || pressure <= 0)
    {
        FatalErrorInFunction
            << "K must be non-negative and pressure must be positive"
            << exit(FatalError);
    }

    return interpolateI0(K*sqrt(pressure/pRef_));
}


scalar LuYangXiModel::turbulentBurningVelocity
(
    const scalar uPrime,
    const scalar nu,
    const scalar pressure
) const
{
    if (uPrime < 0 || nu <= 0 || pressure <= 0)
    {
        FatalErrorInFunction
            << "uPrime must be non-negative; nu and pressure must be positive"
            << exit(FatalError);
    }

    const scalar pressureFactor = sqrt(pressure/pRef_);

    if (uPrime == 0)
    {
        return sL0_*interpolateI0(0);
    }

    const scalar Re = uPrime*integralLengthScale_/nu;
    const scalar K = 0.25*sqr(uPrime/sL0_)*pow(Re, -0.5);
    const scalar I0 = interpolateI0(K*pressureFactor);
    const scalar I0K1 = interpolateI0(pressureFactor);
    const scalar lengthRatio = integralLengthScale_/deltaL0_;
    const scalar xiRate = A_ + B_*(sL0_/1.0)*sqr(I0);
    const scalar C = (1.0 - rhoBurnt_/rhoUnburnt_)/lewisNumber_*I0K1;
    const scalar truncationFactor = 1.0 - exp
    (
        -C*pow(Re, -0.25)*sqrt(lengthRatio)*TInf_*xiRate
       *uPrime/(sL0_*I0)
    );
    const scalar areaRatio = exp
    (
        (TInf_*xiRate + 0.5*log(lengthRatio))*truncationFactor
    );
    const scalar result = sL0_*I0*areaRatio;

    if (!(result > 0) || result != result)
    {
        FatalErrorInFunction
            << "Lu-Yang model produced an invalid turbulent burning velocity"
            << exit(FatalError);
    }

    return result;
}


scalar LuYangXiModel::xi
(
    const scalar turbulentSpeed,
    const scalar laminarSpeed
) const
{
    if (turbulentSpeed <= 0 || laminarSpeed <= 0)
    {
        FatalErrorInFunction
            << "Turbulent and laminar speeds must be positive"
            << exit(FatalError);
    }

    return max(scalar(1), turbulentSpeed/laminarSpeed);
}

}
