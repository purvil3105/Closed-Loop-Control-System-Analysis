# Closed-Loop Control System Analysis using MATLAB

Design and analysis of a **proportional (P) controller** for a unity-feedback
control system using the **root-locus method**, implemented from scratch in
MATLAB. The project takes a single-input single-output plant all the way from
its transfer function to a fully characterised closed-loop design: open- and
closed-loop responses, root locus, pole locations, stability range, and the
standard transient-response metrics (overshoot, settling time, peak time).

> **In one line:** given `G(s) = 1 / [s(s+1)(s+2)]`, choose the proportional
> gain `K` so the closed loop meets a **≤ 20 % overshoot** specification, then
> prove the design is stable and quantify how it behaves.

---

## 1. The system

We control a third-order, **Type-1** plant (one pole at the origin):

```
                 1
G(s) = ---------------------
        s (s + 1) (s + 2)
```

| Property            | Value                                  |
|---------------------|----------------------------------------|
| Open-loop poles     | `s = 0, −1, −2`                        |
| Open-loop zeros     | none                                   |
| System type         | Type 1 (integrator at the origin)      |
| Controller          | Proportional: `C(s) = K`               |
| Closed-loop T(s)    | `K / (s³ + 3s² + 2s + K)`              |

This plant is the *canonical* root-locus teaching example: three real
open-loop poles, no zeros, a clean breakaway point, and a well-defined gain at
which the loop goes unstable — which makes every concept below easy to show
and easy to explain.

---

## 2. Design specification & result

**Specification:** percent overshoot `%OS ≤ 20 %` for a unit-step command.

For a dominant second-order pole pair, `%OS = 100·e^(−πζ/√(1−ζ²))`, so
`%OS ≤ 20 %` requires damping `ζ ≥ 0.456`. We design for **ζ = 0.5** (a small
margin, predicting ≈ 16 % overshoot) and read the gain off the point where the
root locus crosses the `ζ = 0.5` line.

| Design quantity                    | Value                        |
|------------------------------------|------------------------------|
| **Proportional gain K**            | **1.037**                    |
| Dominant closed-loop poles         | `−0.333 ± j0.577` (ζ=0.5)    |
| Natural frequency ωₙ               | 0.667 rad/s                  |
| Non-dominant pole                  | `−2.333` (≈ 7× faster)       |
| Percent overshoot (measured)       | **15.5 %**  ✅ meets spec     |
| Settling time Tₛ (2 %)             | 12.5 s                       |
| Peak time Tₚ                       | 5.9 s                        |
| Rise time (10–90 %)                | 2.6 s                        |
| Steady-state error to a step       | **0** (Type-1 system)        |
| **Stable gain range**              | **0 < K < 6**                |

The gain is obtained two independent ways that agree: a closed-form
factorisation and a reproducible numerical search (`functions/design_P_gain.m`).

---

## 3. Repository structure

```
.
├── main.m                      % master script — runs the whole analysis in 6 cells
├── functions/
│   ├── design_P_gain.m         % finds K for a target dominant damping ratio
│   └── routh_hurwitz.m         % Routh–Hurwitz array + stability verdict (hand-written)
├── figures/                    % all generated plots (PNG)
│   └── _render_figures.py      % optional: regenerate figures without MATLAB (SciPy)
├── docs/
│   └── ANALYSIS.md             % full derivations + interview Q&A
├── README.md
└── LICENSE
```

### How to run

```matlab
>> main          % from the project root (main.m adds functions/ to the path)
```

`main.m` prints a design summary to the console and writes all figures to
`figures/`. It only needs the **Control System Toolbox**.

No MATLAB? The plots can be regenerated with the included SciPy script:

```bash
cd figures && python _render_figures.py
```

---

## 4. Walkthrough of the analysis

### 4.1 Open-loop analysis — why we need feedback

<p align="center">
  <img src="figures/01_open_loop_pzmap.png" width="45%">
  <img src="figures/02_open_loop_step.png" width="52%">
</p>

The open-loop poles sit at `0, −1, −2`. The pole at the origin is a pure
integrator, so the **open-loop step response grows without bound** — the
uncontrolled plant cannot hold a set-point. That is the whole motivation for
closing the loop.

### 4.2 Root locus & gain selection

<p align="center">
  <img src="figures/03_root_locus.png" width="60%">
</p>

As `K` increases from 0, the three closed-loop poles trace the locus:

- **Real-axis segments:** `[−1, 0]` and `(−∞, −2]`.
- **Breakaway point:** the two dominant poles meet and split at `s = −0.423`
  (`K = 0.385`); below this gain the response is over-damped.
- **Asymptotes:** three branches leave at `±60°` and `180°` about the centroid
  `σ = (0−1−2)/3 = −1`.
- **jω-axis crossing:** two branches cross into the right-half plane at
  `s = ±j√2` when `K = 6` — the stability limit.
- **Design point (★):** where the locus meets the `ζ = 0.5` ray, giving
  `K = 1.037`.

### 4.3 Closed-loop response

<p align="center">
  <img src="figures/04_closed_loop_step.png" width="52%">
  <img src="figures/06_closed_loop_pzmap.png" width="45%">
</p>

At `K = 1.037` the closed-loop poles are `−0.333 ± j0.577` (the dominant pair)
and `−2.333`. Because the third pole is ≈ 7× farther from the imaginary axis,
the dominant-pole approximation holds well: the measured overshoot (15.5 %) is
close to the second-order prediction (16.3 %), coming out slightly lower thanks
to the extra pole. Being Type-1, the loop tracks a step with **zero
steady-state error**.

**Effect of the gain.** Sweeping `K` shows the classic trade-off — more gain
means a faster but more oscillatory response, ending in sustained oscillation
at the stability limit:

<p align="center">
  <img src="figures/05_gain_sweep.png" width="60%">
</p>

### 4.4 Stability analysis (Routh–Hurwitz)

The closed-loop characteristic polynomial is `s³ + 3s² + 2s + K`. The
hand-written `routh_hurwitz.m` builds the array:

| Row  | Col 1        | Col 2 |
|------|--------------|-------|
| s³   | 1            | 2     |
| s²   | 3            | K     |
| s¹   | (6 − K)/3    | 0     |
| s⁰   | K            | 0     |

All first-column entries stay positive iff **0 < K < 6**. At the critical gain
`K = 6` the `s¹` row vanishes, placing a pole pair on the imaginary axis at
`s = ±j√2` (ω = 1.414 rad/s) — sustained oscillation:

<p align="center">
  <img src="figures/07_stability_Kcritical.png" width="58%">
</p>

The design gain `K = 1.037` sits comfortably inside the stable range (a ~5.8×
gain margin before instability).

---

## 5. Interview talking points

A few things this project is set up to let you explain clearly:

- **Why root locus?** It shows *every* possible closed-loop pole location as a
  single parameter (`K`) varies, so you can pick a gain to place the dominant
  poles on a target damping line by inspection.
- **Overshoot ↔ damping.** `%OS` depends only on `ζ`; the `ζ = 0.5` line on the
  locus is exactly the ≤ 20 % overshoot constraint drawn in the s-plane.
- **Dominant-pole approximation** and when it is valid (here, third pole ≈ 7×
  farther out → second-order estimates are accurate).
- **Routh–Hurwitz** gives the stable gain range `0 < K < 6` *without* computing
  roots, and the auxiliary row pinpoints the oscillation frequency `√2 rad/s`.
- **System type & steady-state error.** The integrator makes this Type-1, so
  `ess = 0` to a step but finite to a ramp (`ess = 1/Kᵥ`, with `Kᵥ = K/2`).
- **Gain trade-off.** Raising `K` speeds the response but reduces damping — a P
  controller alone cannot independently set speed *and* overshoot here.

See [`docs/ANALYSIS.md`](docs/ANALYSIS.md) for the full derivations.

---

## 6. How this project differs from the reference it was inspired by

This work was inspired by a "proportional controller design using root locus"
exercise, but it is an independent re-implementation:

| Aspect            | This project                                        | Typical reference exercise                     |
|-------------------|-----------------------------------------------------|------------------------------------------------|
| Plant             | 3rd-order Type-1 `1/[s(s+1)(s+2)]` (integrator)     | 4th-order plant with a zero                    |
| Gain selection    | **Reproducible**: analytical + numerical search     | Interactive `rlocfind` (manual mouse-click)    |
| Stability         | Custom `routh_hurwitz.m` + full `0<K<6` gain range  | Visual check only                              |
| Code structure    | Modular `main.m` + reusable functions, cell-by-cell | Single flat script                             |
| Reproducibility   | Same numbers every run; SciPy fallback for figures  | Depends on where the user clicks               |

The transfer function, controller design flow, code organisation, functions,
figures, and write-up here are all original.

---

## 7. References

- N. S. Nise, *Control Systems Engineering* — root locus & transient response.
- K. Ogata, *Modern Control Engineering* — Routh–Hurwitz criterion.
- MathWorks Control System Toolbox: `rlocus`, `feedback`, `stepinfo`, `pzmap`.

## License

Released under the MIT License — see [`LICENSE`](LICENSE).
