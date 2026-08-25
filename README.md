# Lu-Yang XiFoam

An OpenFOAM 7-derived premixed-combustion solver that adds the Lu-Yang turbulent burning velocity model to the XiFoam workflow.

## Provenance

The solver skeleton is derived from the official OpenFOAM 7 XiFoam source at:

<https://github.com/OpenFOAM/OpenFOAM-7/tree/master/applications/solvers/combustion/XiFoam>

The reference checkout used for this project was commit `63349425784a38457964e6470087a2eaac8f0673`.

The model follows Z. Lu and Y. Yang, “Modeling of the turbulent burning velocity for planar and Bunsen flames over a wide range of conditions,” *Acta Mechanica Sinica* 38, 121504 (2022), Eq. (19). The supplied PDF is treated as a scientific reference; it is not copied into the repository.

## Build

Source OpenFOAM 7 first, then run:

```sh
./Allwmake
```

The build creates `libluYangXiModel` and the `luYangXiFoam` executable in the user OpenFOAM library and application directories.

## Model configuration

Set the case dictionary entry to:

```foam
XiModel luYang;
```

and provide a `luYangModel` sub-dictionary:

```foam
luYangModel
{
    sL0                 0.434;
    deltaL0             0.001;
    integralLengthScale 0.003;
    LewisNumber         1.0;
    rhoUnburnt          1.2;
    rhoBurnt            0.2;
    pRef                101325;
    A                   0.317;
    B                   0.033;
    TInf                5.5;

    I0Table
    (
        (0 1.0)
        (1000 1.0)
    );
}
```

All scalar flame and length inputs use SI units. `I0Table` contains pairs of model coordinate and stretch factor. The table must be sorted and cover both the local stretch coordinate and the reference coordinate used by the model.

## Validation

Run the scalar reference tests with:

```sh
python -m unittest tests.test_lu_yang_model -v
```

If OpenFOAM 7 is installed, `./Allwmake` provides the compile check and the case under `tutorials/combustion/luYangXiFoam/RAS/moriyoshiHomogeneous` can be run with the standard OpenFOAM tutorial utilities.

