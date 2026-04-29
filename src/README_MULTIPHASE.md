# OptimTraj — Multi-Phase Extension

## Overview

This restructuring adds **multi-phase trajectory optimization** to OptimTraj while keeping the original single-phase API fully backwards-compatible. The design is inspired by GPOPS-II, as suggested in [Issue #9](https://github.com/MatthewPeterKelly/OptimTraj/issues/9).

---

## File Inventory

### New Files (multi-phase)

| File | Role |
|---|---|
| `optimTrajMultiPhase.m` | Core multi-phase engine — transcribes all phases, builds the combined NLP, calls fmincon |
| `phaseInputValidation.m` | Per-phase analogue of `inputValidation.m` |
| `phaseGetOptions.m` | Per-phase analogue of `getDefaultOptions.m` |
| `linkCstContinuity.m` | Pre-built linkage constraint helpers (continuity, time-continuity, full) |
| `demo/multiPhase/demo_rocketAscent.m` | 2-phase rocket: powered ascent + coast |
| `demo/multiPhase/demo_cartPoleSwingUp.m` | 3-phase cart-pole: swing-up + hold + return |

### Modified Files

| File | Change |
|---|---|
| `optimTraj.m` | Auto-detects `problem.phase` and routes to multi-phase engine; single-phase logic unchanged |

### Preserved Files (single-phase, unchanged)

`inputValidation.m`, `getDefaultOptions.m`, `collectConstraints.m`, `directCollocation.m`, `trapezoid.m`, `hermiteSimpson.m`, `chebyshev.m`, `multiCheb.m`, `rungeKutta.m`, `gpopsWrapper.m`, `animate.m`, `rombergQuadrature.m`, `simpsonQuadrature.m`

---

## Architecture

```
optimTraj(problem)
    │
    ├─ problem.phase present?
    │       │
    │       YES ──► optimTrajMultiPhase(problem)
    │                   │
    │                   ├── phaseInputValidation()  for each phase
    │                   ├── phaseGetOptions()        for each phase
    │                   │
    │                   ├── buildPhasePack()          → local z_i, bounds_i
    │                   ├── buildGlobalDecVar()       → [z_1; z_2; ...; z_N]
    │                   │
    │                   ├── combinedObjective()
    │                   │       ├── pathObj_i + bndObj_i  (per phase)
    │                   │       └── linkObj(phases)        (global)
    │                   │
    │                   ├── combinedConstraints()
    │                   │       ├── defects_i             (dynamics per phase)
    │                   │       ├── pathCst_i + bndCst_i  (per phase)
    │                   │       └── linkCst(phases)        (inter-phase)
    │                   │
    │                   ├── fmincon( combined NLP )
    │                   └── unpackSolution()  → soln.phase(i)
    │
    └─ NO ──► optimTrajSinglePhase(problem)   [original pipeline, unchanged]
```

---

## Multi-Phase Problem Specification

```matlab
% --- Per-phase structs ---
problem.phase(i).func.dynamics  = @(t,x,u) ...;   % REQUIRED
problem.phase(i).func.pathObj   = @(t,x,u) ...;   % optional
problem.phase(i).func.bndObj    = @(t0,x0,tF,xF) ...;  % optional
problem.phase(i).func.pathCst   = @(t,x,u) ...;   % optional
problem.phase(i).func.bndCst    = @(t0,x0,tF,xF) ...;  % optional

problem.phase(i).bounds.initialTime.low / .upp   % scalar
problem.phase(i).bounds.finalTime.low   / .upp   % scalar
problem.phase(i).bounds.state.low       / .upp   % [nState_i, 1]
problem.phase(i).bounds.initialState.low/ .upp   % [nState_i, 1]
problem.phase(i).bounds.finalState.low  / .upp   % [nState_i, 1]
problem.phase(i).bounds.control.low     / .upp   % [nControl_i, 1]

problem.phase(i).guess.time      % [1, nGuess]
problem.phase(i).guess.state     % [nState_i, nGuess]
problem.phase(i).guess.control   % [nControl_i, nGuess]

% --- Inter-phase functions ---
problem.linkCst = @(phases) ...;   % optional: [c, ceq] = linkCst(phases)
problem.linkObj = @(phases) ...;   % optional: obj = linkObj(phases)

% --- Global solver options ---
problem.options.method          = 'trapezoid';   % applied to all phases
problem.options.trapezoid.nGrid = 25;
problem.options.verbose         = 1;
problem.options.nlpOpt          = optimset(...);
```

### Linkage Function Signature

```matlab
% phases(i) has fields: .t0, .x0, .tF, .xF
function [c, ceq] = myLinkCst(phases)
    c   = [];                              % inequality (c <= 0)
    ceq = phases(1).xF - phases(2).x0;    % equality   (ceq == 0)
end
```

### Pre-built Linkage Helpers (in `linkCstContinuity.m`)

```matlab
% Full state continuity between all consecutive phases
problem.linkCst = @(ph) linkCstContinuity(ph);

% Time continuity (tF_i == t0_{i+1})
problem.linkCst = @(ph) linkCstTimeContinuity(ph);

% Both state AND time continuity
problem.linkCst = @(ph) linkCstFull(ph);

% Selective state mapping: [from_phase, from_state, to_phase, to_state]
stateMap = [1 1 2 1; 1 2 2 2];
problem.linkCst = @(ph) linkCstContinuity(ph, stateMap);
```

---

## Multi-Phase Solution Structure

```
soln.phase(i)
    .grid.time       [1, nGrid_i]
    .grid.state      [nState_i, nGrid_i]
    .grid.control    [nControl_i, nGrid_i]
    .interp.state    @(t) → [nState_i, length(t)]
    .interp.control  @(t) → [nControl_i, length(t)]
    .info.maxDefect  scalar — max collocation constraint violation

soln.info
    .exitFlag
    .objVal
    .nlpTime
    .iterations
    .funcCount
    ...  (all fmincon output fields)

soln.problem    % problem as solved (with defaults filled in)
```

---

## Key Design Decisions

### 1. Single combined NLP
All phases are transcribed into one global decision-variable vector `z = [z_1; z_2; ...; z_N]` and a single call to `fmincon`. This handles inter-phase coupling exactly — no nested solving.

### 2. Per-phase independence
Each phase can have different:
- State and control dimensions
- Dynamics functions
- Number of grid points (via `problem.phase(i).options.nGrid`)
- Transcription accuracy

### 3. Backwards compatibility
Detection is based on the presence of `problem.phase`. All existing single-phase code paths are untouched.

### 4. Linkage constraint pattern (GPOPS-II style)
The `linkCst(phases)` function receives boundary values for all phases simultaneously, making it straightforward to express any inter-phase relationship (continuity, state jumps, parameter sharing).

---

## Known Limitations / Future Work

- **Analytic gradients** are not yet supported for multi-phase problems (numerical differences are used).
- **Hermite-Simpson** transcription is partially scaffolded but uses the trapezoid defect by default; HS multi-phase requires the interleaved midpoint grid to be exposed properly in the global packing.
- **Per-phase method selection** (e.g., trapezoid for phase 1, hermiteSimpson for phase 2) is not yet implemented; all phases use the same method.
- **Warm-starting** across outer iterations (struct-array options) is not yet forwarded to the multi-phase engine.
