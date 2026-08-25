# Lu-Yang XiFoam Model Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Create a minimal OpenFOAM-7-derived `luYangXiFoam` solver with the Lu-Yang turbulent burning velocity model integrated into the existing XiFoam workflow.

**Architecture:** Copy only the XiFoam solver sources and required build metadata into this repository. Isolate the paper's scalar algebra in `src/luYangXiModel`, expose it through a `luYang` XiFoam branch, and read all case-specific flame parameters plus the I0 lookup table from `constant/combustionProperties`.

**Tech Stack:** OpenFOAM 7 C++, wmake, Python 3 standard library test harness, GitHub Git remote.

## Global Constraints

- Target API and source layout: OpenFOAM 7.
- Do not copy the complete OpenFOAM-7 source tree.
- Preserve the original XiFoam model branches and add `XiModel luYang`.
- Implement paper Eq. (19) with the constants `A=0.317`, `B=0.033`, `TInf=5.5`, and `pRef=101325 Pa`.
- The I0 lookup table is supplied by the case; automatic Cantera generation is out of scope.
- Do not claim OpenFOAM compilation unless a fresh `wmake` command succeeds.

---

### Task 1: Repository skeleton and source provenance

**Files:**
- Create: `README.md`
- Create: `LICENSE`
- Create: `.gitignore`
- Create: `applications/solvers/combustion/luYangXiFoam/Make/files`
- Create: `applications/solvers/combustion/luYangXiFoam/Make/options`
- Create: `applications/solvers/combustion/luYangXiFoam/`

- [ ] Copy the OpenFOAM-7 XiFoam solver files and preserve their upstream license headers.
- [ ] Rename only the executable and user-facing solver name to `luYangXiFoam`.
- [ ] Add a README section recording the upstream OpenFOAM-7 commit/source URL and the model's paper source.
- [ ] Run `git diff --check` and inspect the copied file list.
- [ ] Commit with `git commit -m "chore: scaffold OpenFOAM 7 XiFoam derivative"`.

### Task 2: Scalar Lu-Yang model with tests first

**Files:**
- Create: `src/luYangXiModel/LuYangXiModel.H`
- Create: `src/luYangXiModel/LuYangXiModel.C`
- Create: `src/luYangXiModel/Make/files`
- Create: `src/luYangXiModel/Make/options`
- Create: `tests/test_lu_yang_model.py`

**Interfaces:**
- `LuYangXiModel::stretchFactor(K, pressure)` returns interpolated `I0`.
- `LuYangXiModel::turbulentBurningVelocity(sL0, uPrime, integralLength, nu, deltaL0, Le, rhoU, rhoB, pressure)` returns scalar `sT`.
- `LuYangXiModel::xi(sT, Su)` returns bounded `Xi = sT/Su`.

- [ ] Write failing Python tests for table interpolation, `I0(K=0)`, monotonic weak-turbulence behavior, and `Xi=sT/Su`.
- [ ] Run `python tests/test_lu_yang_model.py`; verify failure before implementation.
- [ ] Implement the scalar equations from paper Eqs. (6), (17), and (19), including input validation and finite-value guards.
- [ ] Run the tests and verify they pass.
- [ ] Mirror the verified scalar equations in the OpenFOAM C++ model class without changing constants or variable definitions.
- [ ] Commit with `git commit -m "feat: add Lu-Yang turbulent burning velocity model"`.

### Task 3: XiFoam integration and dictionary contract

**Files:**
- Modify: `applications/solvers/combustion/luYangXiFoam/readCombustionProperties.H`
- Modify: `applications/solvers/combustion/luYangXiFoam/bEqn.H`
- Modify: `applications/solvers/combustion/luYangXiFoam/Make/options`
- Create: `applications/solvers/combustion/luYangXiFoam/constant/combustionProperties.example`

- [ ] Add `luYangModel` dictionary parsing for `sL0`, `deltaL0`, `integralLengthScale`, `LewisNumber`, `rhoUnburnt`, `rhoBurnt`, and `I0Table`.
- [ ] Add the `luYang` branch after the existing `fixed`, `algebraic`, and `transport` branches.
- [ ] Compute `uPrime` from the existing XiFoam turbulence fields and `uPrimeCoef`.
- [ ] Compute `Xi = sT/Su`, preserve `St = Xi*Su`, and bound `Xi` at one.
- [ ] Emit model diagnostics for `I0`, `sT`, and `Xi` without changing the original branches.
- [ ] Add a malformed-dictionary test that fails with a clear missing-entry message.
- [ ] Commit with `git commit -m "feat: integrate Lu-Yang model with XiFoam"`.

### Task 4: Tutorial and validation workflow

**Files:**
- Create: `tutorials/combustion/luYangXiFoam/RAS/README.md`
- Create: `tutorials/combustion/luYangXiFoam/RAS/constant/combustionProperties`
- Create: `tutorials/combustion/luYangXiFoam/RAS/system/controlDict`
- Create: `Allwmake`
- Modify: `README.md`

- [ ] Document how to source OpenFOAM-7 and build the solver with `wmake`.
- [ ] Add a minimal case configuration showing the complete Lu-Yang dictionary contract.
- [ ] Run the Python test suite and `git diff --check`.
- [ ] If `WM_PROJECT_DIR` and `wmake` exist, build the solver and run the tutorial setup; otherwise record the environment limitation explicitly.
- [ ] Commit with `git commit -m "docs: add Lu-Yang XiFoam tutorial and build workflow"`.

### Task 5: Push and final verification

- [ ] Inspect `git status`, commit history, and the complete diff.
- [ ] Run the full available test/build commands fresh.
- [ ] Push `main` to `origin`.
- [ ] Verify the remote branch and commit SHA through GitHub.

