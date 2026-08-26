# Detailed Analysis & Derivations

Supporting maths for **Closed-Loop Control System Analysis using MATLAB**.
Everything here is reproduced by `main.m`.

---

## 1. Plant and closed-loop transfer function

Open-loop plant with a proportional controller `C(s) = K` in a unity-feedback
configuration:

```
G(s) = 1 / [s(s+1)(s+2)] = 1 / (s³ + 3s² + 2s)
```

Forward path `L(s) = K·G(s)`. With unity feedback the closed-loop transfer
function is

```
        L(s)        K·G(s)              K
T(s) = -------- = ------------ = -----------------------
       1 + L(s)    1 + K·G(s)     s³ + 3s² + 2s + K
```

so the **closed-loop characteristic equation** is

```
s³ + 3s² + 2s + K = 0.
```

---

## 2. Open-loop behaviour

Poles at `s = 0, −1, −2`, no finite zeros. The factor `1/s` is a pure
integrator: the open-loop unit-step response is the integral of a decaying
term plus a ramp, so it **diverges**. This is why the plant must be placed
inside a feedback loop to be useful.

- **System type = 1** (one pole at the origin).
- Position error constant `Kₚ = lim_{s→0} K·G(s) = ∞` ⇒ zero steady-state
  error to a step.
- Velocity error constant `Kᵥ = lim_{s→0} s·K·G(s) = K/2`. At `K = 1.037`,
  `Kᵥ = 0.518`, so steady-state error to a unit ramp is `1/Kᵥ ≈ 1.93`.

---

## 3. Root-locus construction (by hand)

The locus is the set of `s` satisfying `1 + K·G(s) = 0`, i.e. the points where
the angle of `G(s)` is `180°`.

1. **Branches:** 3 poles, 0 zeros ⇒ 3 branches, all heading to infinity.
2. **Real-axis segments:** a point is on the locus if the number of real
   poles/zeros to its right is odd ⇒ segments `[−1, 0]` and `(−∞, −2]`.
3. **Asymptote centroid:** `σₐ = (Σpoles − Σzeros)/(n − m) = (0−1−2)/3 = −1`.
4. **Asymptote angles:** `(2q+1)·180°/(n−m) = ±60°, 180°`.
5. **Breakaway point:** solve `dK/ds = 0` with `K = −(s³+3s²+2s)`:
   `3s² + 6s + 2 = 0 ⇒ s = −1 ± 1/√3 = −0.423, −1.577`.
   Only `s = −0.423` lies on a real-axis segment, so the breakaway is at
   `s = −0.423`, `K = 0.385`.
6. **jω-axis crossing:** substitute `s = jω` into the characteristic equation
   (see §5) ⇒ `ω = √2`, `K = 6`.

---

## 4. Choosing K for ζ = 0.5 (closed form)

Force the characteristic polynomial to have a complex pair with damping `ζ` and
a real pole at `−p`:

```
s³ + 3s² + 2s + K = (s² + 2ζωₙ s + ωₙ²)(s + p)
```

Matching coefficients:

```
p + 2ζωₙ = 3
ωₙ² + 2ζωₙ·p = 2
K = ωₙ²·p
```

With `ζ = 0.5` we have `2ζωₙ = ωₙ`, so `p = 3 − ωₙ` and

```
ωₙ² + ωₙ(3 − ωₙ) = 2  ⇒  3ωₙ = 2  ⇒  ωₙ = 2/3.
```

Hence `p = 7/3 = 2.333` and

```
K = ωₙ²·p = (2/3)²·(7/3) = 1.037.
```

Dominant poles: `s = ωₙ(−ζ ± j√(1−ζ²)) = −0.333 ± j0.577`.
The numerical solver in `functions/design_P_gain.m` returns the same `K` to
four decimals — a useful cross-check that the code and the algebra agree.

---

## 5. Stability via Routh–Hurwitz

For `s³ + 3s² + 2s + K`:

| Row | Col 1       | Col 2 |
|-----|-------------|-------|
| s³  | 1           | 2     |
| s²  | 3           | K     |
| s¹  | (3·2 − K)/3 = (6 − K)/3 | 0 |
| s⁰  | K           | 0     |

First-column positivity requires `(6 − K)/3 > 0` **and** `K > 0`, giving the
**stable gain range `0 < K < 6`**.

At `K = 6` the `s¹` row is zero. The auxiliary polynomial from the `s²` row is
`3s² + K = 3s² + 6 = 0 ⇒ s = ±j√2`, so the loop oscillates at `ω = √2 ≈ 1.414`
rad/s — the marginal-stability point predicted by the root locus.

---

## 6. Transient-response metrics

Using the dominant pair (`ζ = 0.5`, `ωₙ = 0.667`):

| Metric              | 2nd-order formula                   | Predicted | Measured (`stepinfo`) |
|---------------------|-------------------------------------|-----------|------------------------|
| Percent overshoot   | `100·e^(−πζ/√(1−ζ²))`               | 16.3 %    | 15.5 %                 |
| Peak time `Tₚ`      | `π/(ωₙ√(1−ζ²))`                     | 5.44 s    | 5.9 s                  |
| Settling time `Tₛ`  | `4/(ζωₙ)` (2 % band)                | 12.0 s    | 12.5 s                 |
| Steady-state (step) | Type-1 ⇒ 0 error                    | 1.000     | 1.000                  |

The measured overshoot is a little **below** the ideal second-order value
because the non-dominant pole at `−2.333` adds a touch of extra damping. The
close agreement confirms the dominant-pole approximation is valid here.

---

## 7. Likely interview questions

**Q: Why does more gain reduce damping in this system?**
The dominant poles move along the locus away from the real axis as `K` grows,
so their angle from the negative-real axis increases and `ζ = cos(angle)`
falls. Speed (ωₙ) rises but overshoot worsens — the fundamental P-only
trade-off.

**Q: Can a proportional controller make this loop unstable?**
Yes — for `K ≥ 6` the dominant poles cross into the right-half plane. Root
locus and Routh–Hurwitz both give the same limit.

**Q: How would you cut the overshoot without slowing the response?**
Add derivative action (PD) or a lead compensator to bend the locus leftward,
increasing damping while keeping (or raising) `ωₙ`. A P controller alone
cannot set both independently here.

**Q: Why is steady-state error to a step zero, but not to a ramp?**
The plant is Type 1 (one integrator). Type ≥ 1 gives zero step error; ramp
error is `1/Kᵥ` with `Kᵥ = K/2`, which is finite.

**Q: What does the breakaway point represent physically?**
The gain (`K = 0.385`) below which the closed loop is over-damped (two real
poles). Above it the poles become complex and the response starts to overshoot.
