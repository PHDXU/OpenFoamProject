    Info<< "Reading combustion properties\n" << endl;
    #include "LuYangXiModel.H"

    IOdictionary combustionProperties
    (
        IOobject
        (
            "combustionProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    );

    word SuModel
    (
        combustionProperties.lookup("SuModel")
    );

    dimensionedScalar sigmaExt
    (
        combustionProperties.lookup("sigmaExt")
    );

    word XiModel
    (
        combustionProperties.lookup("XiModel")
    );

    autoPtr<LuYangXiModel> luYangModel;
    if (XiModel == "luYang")
    {
        luYangModel.reset
        (
            new LuYangXiModel
            (
                combustionProperties.subDict("luYangModel")
            )
        );
    }

    dimensionedScalar XiCoef
    (
        combustionProperties.lookup("XiCoef")
    );

    dimensionedScalar XiShapeCoef
    (
        combustionProperties.lookup("XiShapeCoef")
    );

    dimensionedScalar uPrimeCoef
    (
        combustionProperties.lookup("uPrimeCoef")
    );

    ignition ign(combustionProperties, runTime, mesh);
