# Lu-Yang XiFoam Model Design

## Scope

Build a minimal OpenFOAM-7-derived `luYangXiFoam` solver in `PHDXU/OpenFoamProject`. The repository will contain only the XiFoam solver sources needed for the derivative, a standalone Lu-Yang model component, a case dictionary example, tests for the scalar equations, and a minimal tutorial configuration. The complete OpenFOAM-7 source tree is not copied.

The attached Lu and Yang (2022) PDF is treated as a technical reference only. Its Eq. (19) is the model specification for this implementation. Automatic generation of laminar-flame or counterflow-flame lookup tables is outside this first implementation; the case supplies the `I0` table.

## Architecture

The derivative solver keeps the OpenFOAM-7 XiFoam execution flow and original Xi models. A new `luYang` branch calculates the turbulent burning velocity `sT`, then converts it to the XiFoam field using `Xi = sT/Su`, so the existing flux and progress-variable equations continue to use `St = Xi*Su`.

The scalar model is isolated in `src/luYangXiModel` and has no solver-loop responsibilities. It validates inputs, interpolates `I0`, evaluates the paper's stretch and flame-area expressions, and returns finite bounded values. The solver adapter reads the dictionary, obtains `uPrime` from XiFoam's existing turbulence model, and applies the scalar component cell-by-cell.

## Model Inputs

The `luYangModel` dictionary supplies:

- `sL0`: unstrained laminar flame speed.
- `deltaL0`: unstrained laminar flame thickness.
- `integralLengthScale`: turbulence integral length scale.
- `LewisNumber`: mixture Lewis number.
- `rhoUnburnt` and `rhoBurnt`: unburnt and burnt densities.
- `I0Table`: pairs of dimensionless stretch coordinate and stretch factor.

The solver supplies local turbulent velocity fluctuation from `uPrimeCoef*sqrt(2*k/3)`, local viscosity from the thermophysical model, and local pressure. The reference pressure is `101325 Pa`.

## Equation Mapping

The implementation follows:

```text
K = 0.25*(uPrime/sL0)^2*Re^(-1/2)
I0 = table(K*sqrt(p/pRef))
xiRate = 0.317 + 0.033*(sL0/1 m/s)*I0^2

areaRatio = exp(
  [5.5*xiRate + 0.5*ln(lt/deltaL0)]
  * [1 - exp(-C0*I0(K=1)/Le*Re^(-1/4)
             *sqrt(lt/deltaL0)*5.5*xiRate
             *uPrime/(sL0*I0))]
)

sT = sL0*I0*areaRatio
Xi = max(1, sT/Su)
```

The implementation must reject non-positive length scales, flame speeds, viscosity, or Lewis number instead of silently producing invalid fields. The `I0` table must be sorted and cover every requested interpolation coordinate; out-of-range behavior is explicit and documented.

## Configuration and Compatibility

`XiModel` values `fixed`, `algebraic`, and `transport` retain their OpenFOAM-7 behavior. `luYang` is additive. The first version expects a scalar configuration for flame parameters and uses the local turbulence field for `uPrime`, which keeps the model dictionary small and makes the solver integration deterministic.

## Verification

Python tests verify the table interpolation, weak-turbulence limit, finite/bounded outputs, and Xi conversion. If OpenFOAM-7 is installed in the environment, `wmake` compiles the solver and the tutorial is run for a short smoke test. If OpenFOAM-7 is unavailable, the repository records that limitation and still runs all scalar tests and source-level checks.

