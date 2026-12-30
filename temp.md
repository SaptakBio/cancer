## Equation-by-Equation Intuition

This section breaks down the main equations from Steps 1 to 21 term by term—explaining *why* each piece has its mathematical shape and what happens at the extremes. Trivial sums and bookkeeping identities are skipped.

---

### Intuition for Step 7: Hazard Rates and Single-Step Transition Probabilities

*[<- Back to Step 7 Equations](#step-7-hazard-rates-and-single-step-transition-probabilities)*

---

#### Equation 7.1: Saturating Hill Response and Healthy-Baseline Centering

**Master equations:**

```text
h_q(t, i)  = ( C_q(t, i)^hill_q ) / ( C_q(t, i)^hill_q + EC50_q^hill_q )
dh_q(t, i) = h_q(t, i) - h_ref_q

h_add_q(t, i) = h_q(t, i)                          if q in Set_sub_dyn
h_add_q(t, i) = max( 0, h_ref_q - h_q(t, i) )      if q in Set_sub_homeo
h_add_q(t, i) = max( 0, h_q(t, i) - h_ref_q )      if q in Set_sub_endo
```

**High-level structure:** First convert raw physical concentration `C_q` (which can range from `0` to huge numbers in different units) into a bounded biological signal `h_q` in `[0, 1]`. Then shift that signal relative to normal healthy blood (`h_ref_q`) so that a healthy, drug-free box produces zero artificial chemical push.

##### Part A — The Saturating Hill Curve (`h_q`)

```text
h_q(t, i) = ( C_q(t, i)^hill_q ) / ( C_q(t, i)^hill_q + EC50_q^hill_q )
```

- **Why this term exists:** Cells sense drugs, oxygen, and nutrients through receptors and enzymes that eventually fill up. Doubling an already huge drug concentration does not double the biological effect forever.
- **Why this math form:** Dividing `C_q^hill_q` by `C_q^hill_q + EC50_q^hill_q` compresses any non-negative concentration smoothly into `[0, 1]`, cancels concentration units, and lets `hill_q` tune how switch-like the response is.
- **Edge cases:**
  - *When `C_q = 0`:* `h_q = 0` (no signal).
  - *When `C_q = EC50_q`:* `h_q = 0.5` (exact half-maximal response, regardless of `hill_q`).
  - *When `C_q >> EC50_q`:* `C_q^hill_q` dominates the denominator, so `h_q -> 1` (full receptor saturation).

##### Part B — Healthy-Baseline Centering (`h_ref_q` and `dh_q`)

```text
h_ref_q    = 0                                                                 if q in Set_sub_dyn
h_ref_q    = ( C_homeo_q^hill_q ) / ( C_homeo_q^hill_q + EC50_q^hill_q )       if q in Set_sub_homeo U Set_sub_endo
dh_q(t, i) = h_q(t, i) - h_ref_q
```

- **Why this term exists:** Baseline natural rates `haz0` are defined for a normal, well-oxygenated, drug-free tissue. Without subtracting `h_ref_q`, normal blood oxygen, glucose, and baseline blood pH (`C_homeo_acid > 0`) would have non-zero `h_q` and distort `haz0` even in completely healthy tissue.
- **Why this math form:** Subtracting `h_ref_q` centers every substance at `dh_q = 0` under normal healthy blood conditions. Negative `dh_q` means a drop below normal (like hypoxia or starvation); positive `dh_q` means a rise above normal (like drug presence or excess acidity).
- **Edge case:** For zero-baseline endogenous signals like `MMP` and `lysis`, `C_homeo_q = 0` automatically gives `h_ref_q = 0`, so `dh_q = h_q`.

##### Part C — Non-Negative Additive Drive (`h_add_q`)

```text
h_add_q(t, i) = h_q(t, i)                          if q in Set_sub_dyn
h_add_q(t, i) = max( 0, h_ref_q - h_q(t, i) )      if q in Set_sub_homeo   (hypoxia / starvation deficit)
h_add_q(t, i) = max( 0, h_q(t, i) - h_ref_q )      if q in Set_sub_endo    (excess above baseline)
```

- **Why this term exists:** The additive hazard pathway (Equation 7.2) should only turn ON when a harmful stressor is present, and stay strictly `0` at healthy baseline.
- **Why this math form:** The three categories cause stress in opposite directions:
  - *Drugs (`Set_sub_dyn`):* presence itself is the stressor (`h_q`).
  - *Oxygen/nutrients (`Set_sub_homeo`):* **shortage** below normal blood level is the stressor (`h_ref_q - h_q`), clamped at `0` so extra oxygen never creates a negative hazard.
  - *Endogenous byproducts (`Set_sub_endo`):* **excess** above normal blood level is the stressor (`h_q - h_ref_q`), preventing normal arterial pH from triggering acid-induced cell death.
- **Edge case:** In healthy drug-free tissue (`C_q = 0` for drugs, `C_q = C_homeo_q` for oxygen/nutrients/acid), `h_add_q = 0` for every single substance.

**How the parts interact:** `dh_q` is signed (`[-1, 1]`) so it can both speed up and slow down natural rates in the multiplicative exponent, whereas `h_add_q` is strictly non-negative (`[0, 1]`) so direct stress pathways only turn on when a drug, shortage, or excess byproduct actually appears.

**Symbol Intuition Table (Shared Across Equation 7.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `C_q(t, i)` | A | Local concentration of substance `q` in box `i` | Drives `h_q` smoothly from `0` toward `1`; at `0`, `h_q = 0` |
| `EC50_q` | A, B | Potency threshold (concentration needed for 50% effect) | Higher `EC50_q` means the cell is less sensitive (needs more substance to react) |
| `hill_q` | A, B | Cooperativity / steepness of the dose-response curve | Higher `hill_q` turns a gradual slope into a sharp on/off switch around `EC50_q` |
| `h_ref_q` | B, C | Normal healthy blood Hill level | Shifts the "neutral zero point" where natural baseline `haz0` applies |
| `dh_q(t, i)` | B | Signed deviation from healthy baseline | `> 0` pushes multiplicative effects one way; `< 0` pushes the opposite way; `0` leaves `haz0` untouched |
| `h_add_q(t, i)` | C | Pure stress magnitude above (or below) healthy baseline | Directly turns on additive drug/hypoxia/acid pathways; at `0`, additive term turns off |

---

#### Equation 7.2: General Chemical Hazard Rate Formula (`haz1_chem_i`)

**Master equation:**

```text
haz1_chem_i(s, e1, t) =
    haz0(s, e1) * exp( Sum over q in Set_sub of [ Beta_mult(s, e1, q) * dh_q(t, i) ]
                       + Sum over q < r in Set_sub of [ Beta_int(s, e1, q, r) * dh_q(t, i) * dh_r(t, i) ] )
  + max( 0, Sum over q in Set_sub of [ Add_haz(s, e1, q) * h_add_q(t, i) ]
            + Sum over q < r in Set_sub of [ Add_int(s, e1, q, r) * h_add_q(t, i) * h_add_r(t, i) ] )
```

**High-level structure:** `Total chemical hazard = (Part A: Scaled natural rate) + (Part B: Brand-new direct drug/stress rate)`. In continuous-time competing risks, independent parallel mechanisms simply add their hazard rates together.

##### Part A — Modulated Natural Rate (`haz0 * exp(...)`)

```text
haz0(s, e1) * exp( Sum over q of [ Beta_mult(s, e1, q) * dh_q ]
                   + Sum over q < r of [ Beta_int(s, e1, q, r) * dh_q * dh_r ] )
```

- **Why this term exists:** Many substances do not invent a new event—they speed up or slow down a process the cell already does naturally (e.g., cytostatic chemo slowing division, PARP inhibitors slowing DNA repair, or hypoxia stalling growth).
- **Why this math form:** Wrapping sensitivities inside `exp(...)` solves three problems at once:
  1. *Neutral at baseline:* When `dh_q = 0`, `exp(0) = 1`, leaving `haz0` completely unchanged.
  2. *Strictly positive under inhibition:* Even strong inhibitors (`Beta_mult < 0`) shrink the rate smoothly toward `0` without ever creating an impossible negative hazard.
  3. *Proportional stacking:* Because `exp(x + y) = exp(x) * exp(y)`, two 50% inhibitors stack proportionally to 25% of baseline instead of abruptly subtracting past zero.
- **Edge case:** If a transition never happens naturally (`haz0 = 0`), this entire term stays locked at `0` no matter how high drug doses go—which is exactly why Part B is required.

##### Part B — Direct Substance-Induced Additive Pathway (`max(0, ...)`)

```text
max( 0, Sum over q of [ Add_haz(s, e1, q) * h_add_q ]
        + Sum over q < r of [ Add_int(s, e1, q, r) * h_add_q * h_add_r ] )
```

- **Why this term exists:** Some transitions never occur naturally (`haz0 = 0`), such as a cytotoxic drug directly tearing open cell membranes or triggering a specific drug-induced damage jump. Part B lets a drug create hazard directly even when `haz0 = 0`.
- **Why this math form:**
  - *Why no `exp(...)` here:* A bare `exp(0) = 1` would inject a fake hazard rate of `1` with zero drug present. Because `h_add_q` is already a saturating Hill curve in `[0, 1]`, `Add_haz * h_add_q` directly reproduces the classic pharmacology Emax law (`Add_haz` is literally the maximum kill/damage rate at saturating dose).
  - *Why `q < r` and `max(0, ...)`:* Summing over unordered pairs `q < r` counts each drug pair exactly once. `Add_int > 0` models drug synergy; `Add_int < 0` models antagonism; `max(0, ...)` prevents strong antagonism from pulling the additive rate below `0`.
- **Edge case:** When only one drug `q` is present at saturating dose (`h_add_q -> 1`), all cross-terms vanish and Part B equals `Add_haz(s, e1, q)` cleanly.

**How the parts interact:** You rarely need both parts active on every event—purely natural processes that drugs only slow down (like `reproduce`) can set `Add_haz = 0`, while purely drug-induced events have `haz0 = 0` so Part A drops out. On events like `death` or `damage_change`, both run side by side: drugs can both accelerate natural death pathways (Part A) and open independent lethal pathways (Part B). *(Note: for a deficit-drug pair in Part A, `dh_q < 0` and `dh_r > 0` make `dh_q * dh_r < 0`, so interpret the sign of `Beta_int` with that negative product in mind.)*

**Symbol Intuition Table (Shared Across Equation 7.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `haz0(s, e1)` | A | Natural drug-free event rate in healthy blood | Scales all baseline activity; if `0`, Part A disappears and only Part B can trigger the event |
| `Beta_mult(s, e1, q)` | A | How strongly substance `q` speeds up (`> 0`) or inhibits (`< 0`) natural rate `haz0` | Larger positive values amplify `haz0` exponentially; negative values throttle it toward `0`; `0` means no modulation |
| `Beta_int(s, e1, q, r)` | A | Pairwise synergy/antagonism on the natural rate when `q` and `r` act together | Non-zero bends combined effect away from simple proportional stacking; `0` means independent scaling |
| `Add_haz(s, e1, q)` | B | Maximum direct event rate induced purely by substance `q` at saturation | Directly raises peak drug-induced rate even when `haz0 = 0`; if `0`, `q` has no direct additive pathway |
| `Add_int(s, e1, q, r)` | B | Pairwise synergy (`> 0`) or antagonism (`< 0`) between direct pathways of `q` and `r` | Positive values produce supra-additive combination killing; negative values cancel part of the combined effect |

---

#### Equation 7.3: Coupling Mechanical Crowding and Immune Killing (`haz1_i`)

**Master equations:**

```text
haz1_i(s, reproduce, t) = haz1_chem_i(s, reproduce, t) * phi_crowd_i(s, t)

haz_cyc_sub_i(s, phase_next, t) = rate2_chem_i(s, cycle_change, phase_next, t) * phi_crowd_i(s, t)
                                  if (phase(s) = G0 -> G1) or (phase(s) = G1 -> S)
                                = rate2_chem_i(s, cycle_change, phase_next, t)   otherwise
haz1_i(s, cycle_change, t)      = Sum over valid phase_next of haz_cyc_sub_i(s, phase_next, t)

haz1_i(s, death, t) = haz1_chem_i(s, death, t) + haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

**High-level structure:** Chemical concentrations are not the only forces acting on a cell. Physical crowding multiplies division-entry rates downward, while active immune cells add independent parallel death clocks on top of chemical death.

##### Part A — Selective Mechanical Crowding Throttle (`phi_crowd_i`)

```text
haz1_i(s, reproduce, t)         = haz1_chem_i(s, reproduce, t) * phi_crowd_i(s, t)
haz_cyc_sub_i(s, phase_next, t) = rate2_chem_i(...) * phi_crowd_i(s, t)   for G0 -> G1 and G1 -> S
```

- **Why this term exists:** Even in a well-perfused box full of oxygen and glucose, cells cannot divide indefinitely once the box is physically packed tight (contact inhibition).
- **Why this math form:** Multiplying by `phi_crowd_i in [0, 1]` acts as a smooth mechanical brake that works *multiplicatively* with nutrients (abundance of nutrients cannot override zero physical space). Crucially, for `cycle_change`, crowding only multiplies forward growth branches (`G0 -> G1` and `G1 -> S`) while leaving exit/retirement branches (`G1 -> G0`, `G1 -> sen`) unthrottled. Building `haz1_i(s, cycle_change, t)` by summing these sub-hazards means crowding naturally redirects `G1` cells away from `S` phase and into resting `G0` quiescence.
- **Edge case:** When the box hits maximum packing (`phi_crowd_i = 0`), `reproduce`, `G0 -> G1`, and `G1 -> S` drop cleanly to `0`, while `G1 -> G0` and `G1 -> sen` remain active.

##### Part B — Additive Immune Killing Clocks (`death`)

```text
haz1_i(s, death, t) = haz1_chem_i(s, death, t) + haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

- **Why this term exists:** Endogenous T cells and engineered CAR-T cells kill tumor cells through cytotoxic granules/receptors completely separate from chemotherapy or starvation.
- **Why this math form:** In competing risks, independent causes of death (chemo/natural death, T-cell attack, CAR-T attack) act as parallel alarm clocks—so their hazard rates add directly. Adding them *before* computing `HazTot_i` ensures that higher immune killing both increases `Prob1_i(death | s)` and properly lowers the survival probability `Surv_i` of all competing events (like `reproduce`).
- **Edge case:** If no immune cells are present (or for healthy cells with `alpha_imm = alpha_CAR = 0`), both immune terms equal `0` and `haz1_i(s, death, t)` reduces to pure chemical/natural death.

**How the parts interact:** Because every modified hazard enters `HazTot_i` in Equation 7.4, crowding not only freezes cell division—it traps cells in `G0`, which indirectly protects them from `S`/`G2M`-specific chemotherapy drugs while still leaving them exposed to immune killing or non-cycle-specific agents.

**Symbol Intuition Table (Shared Across Equation 7.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `phi_crowd_i(s, t)` | A | Available physical room factor from Step 12 (`1` = empty, `0` = full) | Near `1`, division runs freely; dropping toward `0` halts `G0 -> G1`, `G1 -> S`, and mitosis |
| `haz_cyc_sub_i` | A | Individual hazard for each allowed cell-cycle branch from `phase(s)` | Controls both total `cycle_change` speed and the branching split in Stage 2 |
| `haz_death_Tcell_i` | B | Killing hazard rate from local active endogenous T cells (Step 18) | Directly boosts cell death rate and shrinks probability of surviving to divide; `0` if T cells absent or clone hidden |
| `haz_death_CAR_i` | B | Killing hazard rate from local active CAR-T cells (Step 19) | Directly boosts cell death rate on CAR-target-bearing cells; `0` if CAR-T absent or antigen lost |

---

#### Equation 7.4: Stage 1 Competing-Risks Survival Integral (`Surv_i` and `Prob1_i`)

**Master equations:**

```text
HazTot_i(s, t)         = Sum over e1 != no_change of haz1_i(s, e1, t)
Surv_i(s, t1, t)       = exp( - Integral from u = t1 to t of HazTot_i(s, u) du )
Prob1_i(e1 | s)        = Integral from t = t1 to t2 of [ haz1_i(s, e1, t) * Surv_i(s, t1, t) ] dt
Prob1_i(no_change | s) = Surv_i(s, t1, t2)
```

**Core idea:** Treat each possible macro-event (`damage_change`, `cycle_change`, `mat_change`, `mutation`, `reproduce`, `death`) as a competing random alarm clock whose ticking speed varies continuously as drug levels rise and fall inside `[t1, t2]`. Whichever clock rings first wins the step; if none rings before `t2`, the event is `no_change`.

**Why it is shaped this way:**
- **`Surv_i(s, t1, t) = exp(-Integral HazTot_i)`:** A cell stays untouched up to time `t` only if *none* of the competing clocks ring at any instant `u` between `t1` and `t`. Multiplying tiny survival chances `(1 - HazTot_i(u) du)` across every infinitesimal slice `du` gives the exact exponential of the negative cumulative hazard.
- **`haz1_i(s, e1, t) * Surv_i(s, t1, t) dt`:** This is the exact probability that the cell survives untouched all the way to time `t` (`Surv_i(s, t1, t)`), and then specifically clock `e1` rings during the tiny slice `[t, t + dt]` (`haz1_i * dt`). Integrating over `[t1, t2]` sums that chance across the whole step, capturing rapid drug spikes or wash-outs inside `[t1, t2]`.
- **Automatic normalization to `1`:** By the chain rule of calculus, `d/dt Surv_i(s, t1, t) = -HazTot_i(s, t) * Surv_i(s, t1, t)`. Therefore, summing `Prob1_i(e1 | s)` over all `e1 != no_change` integrates `-d/dt Surv_i` from `t1` to `t2`, yielding `1 - Surv_i(s, t1, t2)` identically. Adding `Prob1_i(no_change | s) = Surv_i(s, t1, t2)` guarantees the Stage 1 probabilities sum to `1` with zero approximation error.

**Extreme-case checks:**
- *When `dt` is very small (`HazTot_i * dt << 1`):* `Surv_i` stays close to `1`, so `Prob1_i(e1 | s)` is approximately `haz1_i * dt` (justifying the single-jump assumption that a cell rarely makes two jumps inside one step).
- *When one event hazard explodes (e.g., lethal chemo surge making `haz1_i(death) -> infinity`):* `Surv_i` crashes to `0` almost immediately, starving all competing events (like `reproduce`) of probability while `Prob1_i(death | s) -> 1` cleanly without ever exceeding `1`.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `HazTot_i(s, t)` | Combined ticking speed of all competing state-changing clocks | Higher values shrink `Surv_i` faster (less `no_change`); if `0`, cell stays frozen (`Prob1(no_change) = 1`) |
| `Surv_i(s, t1, t)` | Probability no event has happened yet between `t1` and `t` | Acts as the "remaining untouched cell" weight inside every Stage 1 integral |
| `Prob1_i(e1 \| s)` | Exact probability that clock `e1` is the first event to ring in `[t1, t2]` | Competes for a fixed probability budget `1 - Surv_i(s, t1, t2)` with all other events |
| `dt = t2 - t1` | Length of one discrete simulation step | Must stay small (`HazTot_i * dt << 1`) so two sequential jumps in one step remain negligible |

---

#### Equation 7.5: Stage 2 & Stage 3 Decoupled Weights and Death-Mode Coupling

**Master equations:**

```text
weight2_i(e2 | s, e1, t)         = rate2_i(s, e1, e2, t) / ( Sum over e2_prime of rate2_i(s, e1, e2_prime, t) )
Prob2_i(e2 | s, e1)              = [ Integral from t1 to t2 of ( weight2_i * haz1_i * Surv_i ) dt ] / Prob1_i(e1 | s)

weight3_i(s_next | s, e1, e2, t) = rate3_i(s, e1, e2, s_next, t) / ( Sum over y of rate3_i(s, e1, e2, y, t) )
Prob3_i(s_next | s, e1, e2)      = [ Integral from t1 to t2 of ( weight3_i * weight2_i * haz1_i * Surv_i ) dt ]
                                   / ( Prob1_i(e1 | s) * Prob2_i(e2 | s, e1) )

Special coupling for e1 = death:
  w2_chem_i(mode | s, t)             = rate2_chem_i(s, death, mode, t) / R_chem_death(t)   for mode in {apoptosis, necrosis}
  rate2_i(s, death, mode, t)         = haz1_chem_i(s, death, t) * w2_chem_i(mode | s, t)
  rate2_i(s, death, immune_lysis, t) = haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

**High-level structure:** Stage 1 decides *whether* and *when* a macro-event `e1` happens. Stages 2 and 3 condition on `e1` having already occurred at some instant `t` inside `[t1, t2]`, and split that event cleanly across its valid sub-outcomes without introducing a fake second waiting-time clock.

##### Part A — Instantaneous Normalized Weights (`weight2_i`, `weight3_i`)

```text
weight2_i(e2 | s, e1, t) = rate2_i(s, e1, e2, t) / ( Sum over e2_prime of rate2_i(s, e1, e2_prime, t) )
```

- **Why this term exists:** You cannot reuse a survival integral (`1 - exp(-Integral rate2)`) in Stage 2 or Stage 3—doing so would leave unused survival probability (`S > 0`) as if a dividing cell could fail to pick daughter types. Once `e1` happens at time `t`, the sub-outcome choice is instantaneous.
- **Why this math form:** Dividing each outcome's positive rate by the sum of all valid outcome rates at time `t` forces `weight2_i` (and similarly `weight3_i`) to sum to `1` identically at every instant `t`, while keeping Stage 2/3 parameters cleanly decoupled from Stage 1's total speed `haz1_i`.
- **Edge case:** If only one outcome `e2` is valid, `weight2_i = 1` automatically (no draw needed).

##### Part B — Time-Averaged Conditional Probabilities and Exact Cancellation (`Prob2_i`, `Prob3_i`)

```text
Prob2_i(e2 | s, e1) = [ Integral from t1 to t2 of ( weight2_i(t) * haz1_i(t) * Surv_i(t1, t) ) dt ] / Prob1_i(e1 | s)
```

- **Why this term exists:** Drug concentrations can change rapidly inside `[t1, t2]` (for example, right after an IV bolus), meaning `weight2_i(t)` at the start of the step can differ from `weight2_i(t)` at the end of the step.
- **Why this math form:** The quantity `[haz1_i(t) * Surv_i(t1, t)] / Prob1_i(e1 | s)` is the exact conditional probability density of *when* event `e1` happened inside `[t1, t2]`. Integrating `weight2_i(t)` against that density computes the exact conditional average of the branching split—and when you multiply `Prob1_i * Prob2_i * Prob3_i`, every denominator cancels algebraically to recover the exact continuous-time jump integral `Trans_i(s, s_next)`.
- **Edge case:** Whenever `Prob1_i(e1 | s) = 0` (forbidden event, such as `reproduce` outside `G2M`), the zero-probability guard skips the division and sets `Trans_i = 0` directly.

##### Part C — Coupling Stage 2 Death Modes to Immune Killing

```text
rate2_i(s, death, mode, t)         = haz1_chem_i(s, death, t) * w2_chem_i(mode | s, t)   (apoptosis, necrosis)
rate2_i(s, death, immune_lysis, t) = haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

- **Why this term exists:** If Stage 2 picked `immune_lysis` using a separate chemical rate table, a box with zero T cells and zero CAR-T cells could still randomly assign cells to `immune_lysis`, and heavy CAR-T killing would not route deaths into `immune_lysis`.
- **Why this math form:** Scaling `apoptosis` and `necrosis` so their sum equals `haz1_chem_i(s, death, t)` while setting `immune_lysis` directly to `haz_death_Tcell_i + haz_death_CAR_i` guarantees the Stage 2 rates sum identically to `haz1_i(s, death, t)`. The fraction of deaths assigned to `immune_lysis` at instant `t` is literally the exact fraction of the total death hazard caused by immune cells.
- **Edge case:** When `haz_death_Tcell_i = haz_death_CAR_i = 0`, `weight2_i(immune_lysis) = 0` and `Prob2_i(immune_lysis | s, death) = 0` strictly.

**How the parts interact:** Together, Parts A, B, and C guarantee three properties at once: Stage 1, 2, and 3 probabilities each sum to `1` with zero leftover mass; parameters stay modular across stages; and multiplying the three stages reproduces exact continuous-time competing-risks dynamics with zero approximation gap between the factored and flat forms.

**Symbol Intuition Table (Shared Across Equation 7.5)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `rate2_i`, `rate3_i` | A | Unnormalized relative preference for each Stage 2 / Stage 3 branch at time `t` | Raising one branch's rate pulls conditional probability away from competing branches; `0` forbids that branch |
| `weight2_i`, `weight3_i` | A, B | Instantaneous conditional branching probabilities at exact event time `t` | Always sum to `1` at every `t`; multiplying them by `haz1_i` gives the exact effective sub-transition hazard |
| `Prob2_i`, `Prob3_i` | B | Step-averaged conditional probabilities over `[t1, t2]` | Denominators cancel cleanly when multiplied by `Prob1_i` to form `Trans_i(s, s_next)` |
| `w2_chem_i(mode \| s, t)` | C | Split of non-immune deaths between neat `apoptosis` and messy `necrosis` | Higher necrosis share increases debris water release (Step 11), `Prod_lysis` (Step 17), and immune priming (Step 18) |
| `R_chem_death(t)` | C | Sum of chemical `apoptosis` and `necrosis` rates | Normalizes `w2_chem_i`; guarded so `0 / 0` never occurs if chemical death is zero |

---

### Intuition for Step 9: Drug and Substance Transport (PK)

*[<- Back to Step 9 Equations](#step-9-drug-and-substance-transport-pk)*

---

#### Equation 9.1: Geometry-Consistent Diffusive Transfer Rate, Detailed Balance, and Capillary Exchange

**Master equations:**

```text
Amt_q(t, comp) = C_q(t, comp) * AV_q(comp)
AV_q(i)        = K_part_q(i) * V_geom_i
D_eff_q_ij     = ( 2 * D_eff_q_i * D_eff_q_j ) / ( D_eff_q_i + D_eff_q_j )
k_diff_q(i, j) = ( D_eff_q_ij * Area_ij / d_ij ) / AV_q(i)     for j in Nbr_i(t)

Detailed balance:
k_diff_q(i, j) * AV_q(i) = D_eff_q_ij * Area_ij / d_ij = k_diff_q(j, i) * AV_q(j)

Well-perfused central pool (Set_Nc \ Set_loc_q):
C_q(t, i)  = C_q(t, c) = C_q(t, c_non)
AV_q(c)    = AV_q(c_non) + Sum over i in Set_Nc \ Set_loc_q of AV_q(i)
Amt_q(t,c) = Amt_q(t, c_non) + Sum over i in Set_Nc \ Set_loc_q of Amt_q(t, i)
```

**High-level structure:** Convert physical 3D box geometry (`V_geom_i`, `Area_ij`, `d_ij`) and tissue transport properties (`K_part_q`, `D_eff_q`, `k_vasc_q`) into compartmental PK rate constants that automatically obey Fick's law of diffusion and exact mass conservation even when coarse and finely split octree boxes sit side by side.

##### Part A — Apparent Volume and Tissue Partitioning (`AV_q(i)`)

```text
Amt_q(t, comp) = C_q(t, comp) * AV_q(comp)
AV_q(i)        = K_part_q(i) * V_geom_i
```

- **Why this term exists:** Different substances occupy different fractions of tissue space. A water-soluble extracellular drug can only dissolve in the interstitial water fraction (`K_part_q ~ 0.2-0.4`), while a lipophilic drug that binds intracellular lipids or proteins can accumulate far more mass per unit volume than blood plasma (`K_part_q > 1`).
- **Why this math form:** Tracking total mass `Amt_q` (instead of concentration `C_q` directly) in the ODEs guarantees conservation when volumes differ across boxes or split/merge in Step 14. Scaling `AV_q(i)` linearly with fixed box volume `V_geom_i` keeps `AV_q(i)` constant between scans, divides cleanly by `8` on a 1-to-8 split, and sums exactly on an 8-to-1 merge.
- **Edge case:** Under the optional dynamic `AV_q(i, t)` extension, holding `Amt_q(t, i)` fixed and recomputing `C_q = Amt_q / AV_q` ensures swelling or shrinking fluid space changes local concentration realistically without silently creating or destroying drug molecules.

##### Part B — Harmonic Mean Face Diffusivity (`D_eff_q_ij`)

```text
D_eff_q_ij = ( 2 * D_eff_q_i * D_eff_q_j ) / ( D_eff_q_i + D_eff_q_j )
```

- **Why this term exists:** Neighboring boxes `i` and `j` can have very different tissue densities (for example, loose healthy margin bordering a dense fibrotic tumor rim), so we need one effective diffusivity across their shared face.
- **Why this math form:** A molecule crossing from the center of box `i` to the center of box `j` travels through two resistances in *series* (half of box `i`, then half of box `j`). Resistances in series add, so conductances (`D_eff_q`) combine via the **harmonic mean**, not a simple arithmetic average. It is also strictly symmetric (`D_eff_q_ij = D_eff_q_ji`).
- **Edge case:** If box `j` is an impenetrable barrier (`D_eff_q_j -> 0`), a naive arithmetic average would still let `0.5 * D_eff_q_i` leak through, whereas the harmonic mean cleanly forces `D_eff_q_ij -> 0` (zero flux across a wall).

##### Part C — Shared-Face Rate Constant & Automatic Detailed Balance (`k_diff_q(i, j)`)

```text
k_diff_q(i, j) = ( D_eff_q_ij * Area_ij / d_ij ) / AV_q(i)
```

- **Why this term exists:** This links classical finite-volume 3D diffusion directly to first-order compartmental PK transfer rates (`rate * Amt_q`).
- **Why this math form:**
  - *`Area_ij / d_ij`:* Larger shared window area `Area_ij` lets more molecules cross per unit time; larger center-to-center distance `d_ij` flattens the concentration gradient and slows transfer.
  - *Dividing by `AV_q(i)`:* Because the ODE multiplies `k_diff_q(i, j)` by `Amt_q(t, i) = C_q(t, i) * AV_q(i)`, dividing by `AV_q(i)` cancels it out so the actual diffusive flux becomes `(D_eff_q_ij * Area_ij / d_ij) * (C_q(t, i) - C_q(t, j))` — exact Fick's law.
  - *Automatic detailed balance:* Multiplying by `AV_q(i)` gives `D_eff_q_ij * Area_ij / d_ij`, which is symmetric in `i` and `j`. Therefore, `k_diff_q(i, j) * AV_q(i) = k_diff_q(j, i) * AV_q(j)` holds automatically even when a large coarse box borders a tiny split sub-box.
- **Edge case:** When two neighbor boxes reach equal concentration (`C_q(t, i) = C_q(t, j)`), forward flux `k_diff_q(i, j) * Amt_q(i)` and reverse flux `k_diff_q(j, i) * Amt_q(j)` cancel to exactly `0`, even if `V_geom_i != V_geom_j`.

##### Part D — Separate Capillary Exchange (`k_vasc_q`) & Well-Perfused Pool (`Set_Nc`)

```text
k_vasc_q(i) = direct capillary blood-to-box exchange rate constant (1 / time)
C_q(t, i)   = C_q(t, c) = C_q(t, c_non)   for all i in Set_Nc \ Set_loc_q
```

- **Why this term exists:** Molecules enter a box via two physically distinct routes: diffusing across box faces from neighbors (`k_diff_q(i, j)`, which depends on face geometry `Area_ij / d_ij`), and crossing local capillary walls directly from blood (`k_vasc_q(i)`, which is a local microvascular property independent of box size). Meanwhile, well-perfused boxes (`Set_Nc`) equilibrate so fast with arterial blood that solving separate ODEs for them wastes compute.
- **Why this math form:** Separating `k_vasc_q(i)` as an intensive rate (`1 / time`) ensures capillary exchange does not warp when boxes split or merge in Step 14, while lumping `Set_Nc \ Set_loc_q` into the single central pool `c` reduces thousands of stiff well-perfused ODEs into one equation.
- **Edge case:** If a box is inside a direct needle injection depot (`i in Set_loc_q`), it is temporarily pulled out of `Set_Nc \ Set_loc_q` (subtracting its `AV_q(i)` from `AV_q(c)`) so the uniform-blood shortcut does not instantly dilute the local needle dose across the whole body.

**How the parts interact:** Together, Parts A–D turn the adaptive 3D octree mesh into an exact finite-volume mass-conserving PK network: `Set_Nc` supplies fast blood equilibration, `k_diff_q` drives geometry-consistent 3D diffusion across mixed box sizes, and `k_vasc_q` handles local capillary leakage and washout without conflating surface diffusion with vascular exchange.

**Symbol Intuition Table (Shared Across Equation 9.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `AV_q(comp)` | A, C, D | Effective storage volume of substance `q` in compartment `comp` | Larger `AV_q` holds more drug mass at the same plasma-equivalent concentration `C_q` |
| `K_part_q(i)` | A | Tissue-to-plasma affinity / accessible volume fraction of box `i` | Higher values mean tissue acts like a sponge soaking up more drug mass per unit `V_geom_i` |
| `D_eff_q_i`, `D_eff_q_ij` | B, C | Effective mobility of substance `q` through tissue (lower for bulky antibodies) | Higher values speed up penetration; if either side hits `0`, harmonic mean `D_eff_q_ij = 0` |
| `Area_ij`, `d_ij` | C | Shared face window area and center-to-center distance between neighbors | Bigger `Area_ij` or smaller `d_ij` speeds up diffusive equilibration across the face |
| `k_diff_q(i, j)` | C | First-order face-diffusion rate constant leaving box `i` toward `j` | Automatically scales inversely with `AV_q(i)` so unequal-sized boxes still reach equal `C_q` |
| `k_vasc_q(i)` | D | Local capillary wall exchange speed between blood `c` and box `i` | High in `Set_Nc`, low/near `0` in hypoxic `Set_Np`; if `0`, box relies purely on neighbor diffusion |

---

#### Equation 9.2: Upwind Convective Solute Transport (Interstitial Fluid Drug Drag)

**Master equations:**

```text
Conv_nbr_q(t, i) = rf_q * Sum over j in Nbr_i(t) of [ Q_fl_j_to_i * C_q(t, j) - Q_fl_i_to_j * C_q(t, i) ]

Conv_vl_q(t, i)  = rf_vasc_q * ( Q_vasc_in_i * C_q_blood - beta_fl_i * Q_vasc_out_i * C_q(t, i) )
                 - rf_q * Q_lymph_eff_i * C_q(t, i)
```

**High-level structure:** `Convective solute inflow = (Part A: Molecules swept across neighbor faces by Darcy fluid flow) + (Part B: Molecules carried in/out across blood vessels and flushed out through lymphatics)`.

##### Part A — Upwind Neighbor-to-Neighbor Fluid Drag (`Conv_nbr_q`)

```text
Conv_nbr_q(t, i) = rf_q * Sum over j in Nbr_i(t) of [ Q_fl_j_to_i * C_q(t, j) - Q_fl_i_to_j * C_q(t, i) ]
```

- **Why this term exists:** Solid tumors build high internal fluid pressure (`P_fluid_i` in Step 13), pushing interstitial water outward toward the tumor rim. Molecules dissolved in that water get physically swept outward against inward diffusion — a major reason large antibodies struggle to penetrate solid tumors.
- **Why this math form:**
  - *Upwind concentration:* Fluid moving from `j -> i` (`Q_fl_j_to_i >= 0`) carries the *origin* box's concentration `C_q(t, j)`, while fluid leaving `i -> j` (`Q_fl_i_to_j >= 0`) carries `C_q(t, i)`. Because outflow only drains using `C_q(t, i)`, concentration can never be driven negative (unlike central-difference averaging), and the flux leaving `i` equals the exact flux entering `j`.
  - *Retardation factor `rf_q in [0, 1]`:* Small freely dissolved drugs ride along with water (`rf_q ~ 1`), whereas bulky antibodies or matrix-bound drugs snag on ECM fibers (`rf_q < 1`).
- **Edge case:** Setting `rf_q = 0` turns off convective tissue drag completely and reverts to pure diffusion; when pressures match (`Q_fl_i_to_j = Q_fl_j_to_i = 0`), `Conv_nbr_q = 0`.

##### Part B — Upwind Transvascular Filtration and Lymphatic Washout (`Conv_vl_q`)

```text
Conv_vl_q(t, i) = rf_vasc_q * ( Q_vasc_in_i * C_q_blood - beta_fl_i * Q_vasc_out_i * C_q(t, i) )
                - rf_q * Q_lymph_eff_i * C_q(t, i)
```

- **Why this term exists:** Water filtering out of leaky capillaries carries dissolved blood drugs into the tumor, while water reabsorbed into capillaries or drained by one-way lymphatic vessels flushes drugs out of the tissue.
- **Why this math form:** Each non-negative directed fluid stream multiplies its upwind concentration: vascular inflow `Q_vasc_in_i` brings in blood concentration `C_q_blood` (`C_q(t, c)` for Categories 1–2, `C_homeo_q` for Category 3), while limited vascular outflow `beta_fl_i * Q_vasc_out_i` and one-way lymphatic drainage `Q_lymph_eff_i` carry away local concentration `C_q(t, i)`. Using a separate transvascular sieving factor `rf_vasc_q` (`1` minus the Staverman reflection coefficient) reflects the fact that capillary vessel walls filter large proteins much more tightly than open interstitial tissue does.
- **Edge case:** Inside a tumor core with crushed lymphatics (`Q_lymph_eff_i = 0`) and fluid pressure near capillary pressure (`Q_vasc_in_i -> 0`), convective blood delivery stalls automatically — reproducing real tumor vascular resistance.

**How the parts interact:** Because `C_q(t, i) = Amt_q(t, i) / AV_q(i)` and the Step 13 fluid fluxes are held quasi-static over `[t, t + dt]`, adding `Conv_nbr_q + Conv_vl_q` keeps the entire PK ODE system strictly linear in `Amt_q` while coupling fluid mechanics directly to drug delivery.

**Symbol Intuition Table (Shared Across Equation 9.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `rf_q` | A, B | Tissue convective sieving / carry fraction (`0` = sticks to tissue, `1` = rides freely with water) | Higher values strengthen outward pressure-driven drug washout; `0` disables tissue/lymph convection |
| `rf_vasc_q` | B | Capillary-wall convective sieving factor (`1` minus reflection coefficient) | Low for bulky ~150 kDa antibodies (poor convective extravasation); high for small molecules; `0` disables vascular convection |
| `Q_fl_j_to_i`, `Q_fl_i_to_j` | A | Limited directed Darcy fluid volume flows across shared face `(i, j)` (Step 13) | Stronger outward tumor fluid flow sweeps drugs away from the core; `0` means no convective neighbor drag |
| `Q_vasc_in_i`, `beta_fl_i * Q_vasc_out_i` | B | Non-negative capillary filtration inflow and limited reabsorption outflow (Step 13) | Higher inflow pulls blood drug into tissue; high `P_fluid_i` kills inflow and stalls drug delivery |
| `Q_lymph_eff_i` | B | Limited one-way lymphatic fluid drainage rate (Step 13) | Higher drainage in healthy margin clears leaked drug/byproducts faster; `0` in tumor core traps fluid/solutes |
| `C_q_blood` | B | Driving plasma concentration (`C_q(t, c)` for Cat. 1–2; `C_homeo_q` for Cat. 3) | Sets the concentration entering with capillary filtration `Q_vasc_in_i` |

---

#### Equation 9.3: Category 1 Local Box and Peripheral Body Transport ODEs

**Master equations:**

```text
1) Non-tumor peripheral body (a = p_body):
dAmt_q(t, p_body) / dt =
  - k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  - ( k_decay_q + k_bind_q(p_body) ) * Amt_q(t, p_body)

2) Any local-ODE tumor or margin box: a in (Set_Np U Set_loc_q)
dAmt_q(t, a) / dt =
    R_q_inj(t, a)
  + Sum over j in Nbr_a(t) of [ k_diff_q(j, a) * Amt_q(t, j) - k_diff_q(a, j) * Amt_q(t, a) ]
  - k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) )
  - ( k_decay_q + k_bind_q(a) ) * Amt_q(t, a)
  + Conv_nbr_q(t, a)
  + Conv_vl_q(t, a)
```

**High-level structure:** `Rate of change of drug mass in box a = (Part A: Needle injection) + (Part B: Net neighbor diffusion) - (Part C: Net capillary washout to blood) - (Part D: Decay and cellular binding) + (Part E: Fluid drag)`, while `p_body` acts as a whole-body peripheral storage reservoir buffering blood drug levels.

##### Part A — Non-Tumor Peripheral Body Reservoir (`dAmt_q(t, p_body) / dt`)

```text
dAmt_q(t, p_body) / dt =
  - k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  - ( k_decay_q + k_bind_q(p_body) ) * Amt_q(t, p_body)
```

- **Why this term exists:** Real drugs do not sit only in blood and the tumor — they soak into muscle, fat, and slow organs (`p_body`) right after an IV dose, and slowly bleed back out into blood later (producing the classic two-phase PK decay curve and driving slow peripheral nerve toxicity in Step 15b).
- **Why this math form:** Writing exchange as `-k_diff_q(p_body, c) * (Amt_q(p_body) - C_q(t, c) * AV_q(p_body))` embeds detailed balance directly: flow automatically reverses sign when `C_q(p_body)` crosses `C_q(t, c)` and stops identically when `C_q(p_body) = C_q(t, c)`.
- **Edge case:** When blood clears fast after an infusion (`C_q(t, c) < C_q(t, p_body)`), the bracket turns positive and `p_body` slowly releases stored drug back into `c`, prolonging low-level exposure.

##### Part B — Local Injection and Shared-Face Neighbor Diffusion

```text
R_q_inj(t, a) + Sum over j in Nbr_a(t) of [ k_diff_q(j, a) * Amt_q(t, j) - k_diff_q(a, j) * Amt_q(t, a) ]
```

- **Why this term exists:** Unifies poorly perfused boxes (`Set_Np`) and intratumoral needle-depot boxes (`Set_loc_q`, Step 10) inside one exact local ODE.
- **Why this math form:** `R_q_inj(t, a)` injects mass locally (`0` outside `Set_loc_q`). The neighbor sum adds inflow from every face neighbor `j` and subtracts outflow to `j`. If a neighbor `j` happens to be well-perfused (`j in Set_Nc \ Set_loc_q`), substituting `Amt_q(t, j) = C_q(t, c) * AV_q(j)` seamlessly supplies drug from the well-perfused rim into the poorly perfused interior.
- **Edge case:** When `a` sits deep in a hypoxic core surrounded by other `Set_Np` boxes, drug must cascade box-by-box from the outer `Set_Nc` rim, naturally creating spatial penetration lag and sanctuary pockets.

##### Part C — Direct Capillary Blood Equilibration (`k_vasc_q`)

```text
- k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) )
```

- **Why this term exists:** Even poorly perfused boxes (`Set_Np`) can retain tiny residual capillaries, and well-perfused needle-depot boxes (`Set_loc_q intersect Set_Nc`) experience strong capillary washout back into the bloodstream.
- **Why this math form:** Factoring out `AV_q(a)` shows this equals `-k_vasc_q(a) * AV_q(a) * (C_q(t, a) - C_q(t, c))`. When blood concentration is higher than local tissue (`C_q(t, c) > C_q(t, a)`), the sign flips positive and capillaries *deliver* drug; after intratumoral injection (`C_q(t, a) >> C_q(t, c)`), the term is negative and capillaries *wash* drug out into `c`.
- **Edge case:** For a completely avascular necrotic core (`k_vasc_q(a) = 0`), capillary exchange shuts off completely.

##### Part D — Spontaneous Decay, Cellular Binding/Consumption, and Fluid Drag

```text
- ( k_decay_q + k_bind_q(a) ) * Amt_q(t, a) + Conv_nbr_q(t, a) + Conv_vl_q(t, a)
```

- **Why this term exists:** Drugs can spontaneously degrade (`k_decay_q`) or get irreversibly bound/metabolized by tumor cells (`k_bind_q(a)` — the "binding-site barrier" that traps drugs in outer cell layers before they reach deep cells), while fluid flow (`Conv_nbr_q + Conv_vl_q`) pushes or flushes dissolved solute.
- **Why this math form:** Multiplying by `Amt_q(t, a)` keeps the ODE strictly linear and guarantees `Amt_q` can never drop below `0` (as `Amt_q -> 0`, loss slows to `0`). Holding `k_bind_q(a)` quasi-static over `[t, t + dt]` (updated each step as a linear function of local cell counts) bridges discrete stochastic cell counts with smooth continuous PK ODEs.
- **Edge case:** When local concentration is much higher than receptor/enzyme saturation `Km_bind_q` (such as receptor-saturating antibodies under TMDD), linear `-k_bind_q * Amt_q` overestimates uptake and can be swapped for saturable Michaelis-Menten uptake `-Vmax_bind_q * C_q / (Km_bind_q + C_q)`.

**How the parts interact:** Penetration into a poorly perfused tumor core is a direct tug-of-war between inward supply (face diffusion from `Set_Nc` + residual `k_vasc_q` + `Conv_vl_q` inflow) and local sinks/barriers (cellular binding `k_bind_q` + decay `k_decay_q` + outward interstitial fluid drag `Conv_nbr_q`).

**Symbol Intuition Table (Shared Across Equation 9.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `R_q_inj(t, a)` | B | Direct local intratumoral injection rate into box `a` (Step 10) | Builds a high local drug peak inside `Set_loc_q`; `0` for IV-only dosing or outside depot |
| `k_diff_q(p_body, c)` | A | Equilibration speed between non-tumor body tissues and blood | Higher values speed up distribution phase; `0` decouples peripheral body storage |
| `k_vasc_q(a)` | C | Direct capillary exchange rate in box `a` | Higher values speed up both arterial supply (IV) and blood washout (intratumoral depot) |
| `k_decay_q` | D | Spontaneous chemical breakdown / enzymatic inactivation rate | Shortens drug half-life locally in tissue; `0` for chemically stable drugs |
| `k_bind_q(a)` | D | Local cellular uptake / binding sink rate (scales with cell counts) | Higher values steepen drug drop-off into the core (binding-site barrier); `0` if cells do not consume `q` |
| `Conv_nbr_q`, `Conv_vl_q` | D | Net convective solute transport from Step 13 fluid flows (Eq. 9.2) | Outward tumor fluid pressure resists inward diffusion, especially for bulky antibodies |

---

#### Equation 9.4: Category 1 Central Pool Mass-Conserving ODE (`dAmt_q(t, c) / dt`)

**Master equation:**

```text
dAmt_q(t, c) / dt =
    R_q_sys(t) + MetabIn_q(t) - k_elim_q(t) * Amt_q(t, c)
  + k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  + Sum over a in (Set_Np U Set_loc_q) of [ k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) ) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
        [ k_diff_q(a, j) * Amt_q(t, a) - k_diff_q(j, a) * C_q(t, c) * AV_q(j) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      [ rf_q * Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
          ( Q_fl_a_to_j * C_q(t, a) - Q_fl_j_to_a * C_q(t, c) ) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      [ rf_vasc_q * ( beta_fl_a * Q_vasc_out_a * C_q(t, a) - Q_vasc_in_a * C_q(t, c) )
        + rf_q * Q_lymph_eff_a * C_q(t, a) ]
```

**High-level structure:** `Rate of change of central blood+Set_Nc mass = (Part A: Systemic sources & organ clearance) + (Part B: Equal-and-opposite return from p_body and capillaries) + (Part C: Equal-and-opposite face diffusion across the Set_Nc boundary) + (Part D: Equal-and-opposite convective return across faces, vessels, and lymphatics)`.

##### Part A — Systemic Dosing, Metabolic Inflow, and Organ Elimination

```text
R_q_sys(t) + MetabIn_q(t) - k_elim_q(t) * Amt_q(t, c)
```

- **Why this term exists:** This is the core systemic PK engine: drugs enter blood via IV infusion (`R_q_sys`) or liver conversion from a parent prodrug (`MetabIn_q`, Step 17), and leave the body through hepatic/renal elimination (`k_elim_q(t)`, Step 15).
- **Why this math form:** Using time-dependent `k_elim_q(t)` (held quasi-static over each step) links liver and kidney damage directly back into blood drug clearance while keeping the ODE strictly linear during `[t, t + dt]`.
- **Edge case:** If liver or kidney damage lowers `k_elim_q(t)`, blood concentration `C_q(t, c)` stays elevated longer — naturally creating a clinical overdose/toxicity spiral.

##### Part B — Equal-and-Opposite Peripheral Body and Capillary Return

```text
+ k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
+ Sum over a in (Set_Np U Set_loc_q) of [ k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) ) ]
```

- **Why this term exists:** Every molecule that leaves `c` into `p_body` or crosses capillary walls into a local-ODE box `a` must be deducted from `c`, and every molecule washing back out of `a` (for example, from an intratumoral injection) must be added to `c`.
- **Why this math form:** These two terms are the **exact sign-reversed twins** of the capillary and peripheral-exchange terms in Equation 9.3, summed over the union `Set_Np U Set_loc_q` so boxes belonging to both `Set_Np` and `Set_loc_q` are counted strictly once.
- **Edge case:** After a local intratumoral injection (`Amt_q(t, a) >> C_q(t, c) * AV_q(a)`), this term becomes positive and captures exact systemic spillover into the bloodstream (which then drives any mild systemic organ toxicity in Step 15).

##### Part C — Equal-and-Opposite Diffusive Boundary Return

```text
+ Sum over a in (Set_Np U Set_loc_q) of
    Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
      [ k_diff_q(a, j) * Amt_q(t, a) - k_diff_q(j, a) * C_q(t, c) * AV_q(j) ]
```

- **Why this term exists:** Because well-perfused boxes `j in Set_Nc \ Set_loc_q` are lumped inside the central pool `c` (and do not run their own ODE), any drug diffusing across a shared face between a local-ODE box `a` and a well-perfused neighbor `j` enters or leaves `Amt_q(t, c)`.
- **Why this math form:** Summing over every interface pair `(a, j)` where `a in (Set_Np U Set_loc_q)` and `j in (Set_Nc \ Set_loc_q)` creates the exact negative mirror of the `(j, a)` face-diffusion terms in Equation 9.3(2).
- **Edge case:** If all tumor boxes are poorly perfused (`Set_Nc` empty), this double sum vanishes cleanly.

##### Part D — Equal-and-Opposite Convective Return (Faces, Capillaries, and Lymphatics)

```text
+ Sum over a in (Set_Np U Set_loc_q) of
    [ rf_q * Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
        ( Q_fl_a_to_j * C_q(t, a) - Q_fl_j_to_a * C_q(t, c) ) ]
+ Sum over a in (Set_Np U Set_loc_q) of
    [ rf_vasc_q * ( beta_fl_a * Q_vasc_out_a * C_q(t, a) - Q_vasc_in_a * C_q(t, c) )
      + rf_q * Q_lymph_eff_a * C_q(t, a) ]
```

- **Why this term exists:** Just like diffusion, convective fluid drag across the `(Set_Np U Set_loc_q) <-> (Set_Nc \ Set_loc_q)` boundary and across capillary/lymphatic walls must conserve total drug mass in the body.
- **Why this math form:** Every convective term is the exact opposite of Equation 9.2 applied to `a in (Set_Np U Set_loc_q)`. Note that lymphatic drainage `+ rf_q * Q_lymph_eff_a * C_q(t, a)` returns solute to central blood `c` because lymphatic vessels physically empty back into the central venous bloodstream (the thoracic duct).
- **Edge case:** Summing `dAmt_q/dt` across `c`, `p_body`, and every `a in (Set_Np U Set_loc_q)` cancels Parts B, C, and D identically to `0`, leaving exact global mass balance: `d(Total Body Mass)/dt = Total Dosing + Metabolic Production - Central Elimination - Local Decay & Binding`.

**How the parts interact:** Parts B, C, and D guarantee airtight bookkeeping across the hybrid boundary separating well-perfused lumped boxes (`Set_Nc \ Set_loc_q`) from individually solved spatial boxes (`Set_Np U Set_loc_q`), whether a drug is infused IV into `c` or injected directly into a tumor depot.

**Symbol Intuition Table (Shared Across Equation 9.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `R_q_sys(t)` | A | Systemic IV administration rate into blood `c` | Directly drives blood peak `C_q(t, c)`; `0` between infusions or for pure intratumoral therapy |
| `MetabIn_q(t)` | A | Hepatic/systemic production of active metabolite `q` from parent drugs (Step 17) | Acts as a delayed internal source for prodrug metabolites; `0` for parent drugs |
| `k_elim_q(t)` | A | Organ-dependent systemic clearance rate from blood (Step 15) | Higher values shorten systemic half-life; drops when `Dmg_liver` or `Dmg_kidney` rises |
| `Set_Np U Set_loc_q` | B, C, D | Exact set of boxes running individual local ODEs for substance `q` | Prevents double-counting boxes that are both poorly perfused and inside a needle depot |
| `Nbr_a intersect (Set_Nc \ Set_loc_q)` | C, D | Well-perfused neighbors of `a` whose mass lives inside central pool `c` | Defines the exact spatial boundary where local box fluxes must return to `dAmt_q(t, c) / dt` |

---

#### Equation 9.5: Category 2 Homeostatic Clamp vs. Category 3 Endogenous Transport ODE

**Master equations:**

```text
Category 2 (Homeostatic solutes, q in Set_sub_homeo, e.g., O2, glucose):
  C_q(t, comp)   = C_homeo_q                  for all comp in Set_Sc
  Amt_q(t, comp) = C_homeo_q * AV_q(comp)     for all comp in Set_Sc
  (For a in Set_Np: solve Eq. 9.3(2) with R_q_inj = 0, k_decay_q = 0, and C_q(t, c) = C_homeo_q.)

Category 3 (Endogenous / tumor-produced substances, q in Set_sub_endo, e.g., MMP, acid, lysis):
  Solved across ALL active boxes i in Set_grid_active(t) (both Set_Nc and Set_Np):
  dAmt_q(t, i) / dt =
      Prod_q(t, i)
    + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
    - k_vasc_q(i) * ( Amt_q(t, i) - C_homeo_q * AV_q(i) )
    - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
    + Conv_nbr_q(t, i)
    + Conv_vl_q(t, i)
```

**High-level structure:** Both Category 2 and Category 3 fix systemic arterial blood at a steady physiological baseline `C_homeo_q`, but they treat well-perfused tumor boxes (`Set_Nc`) in opposite ways because blood-supplied nutrients enter *from* blood whereas tumor-secreted molecules originate *inside* tissue.

##### Part A — Category 2 Homeostatic Clamping (`O2`, Glucose, Nutrients)

```text
C_q(t, comp)   = C_homeo_q                  for all comp in Set_Sc
Amt_q(t, comp) = C_homeo_q * AV_q(comp)     for all comp in Set_Sc
```

- **Why this term exists:** If you ran a Category 1 central ODE for oxygen with `k_elim_O2 = 0`, peripheral and tumor cell consumption (`k_bind_O2 > 0` in `Set_Np`) would continuously drain oxygen out of blood `c` until the simulated patient suffocated. In reality, lungs and liver automatically replenish arterial blood oxygen and glucose.
- **Why this math form:** Replacing the central ODE with a fixed Dirichlet boundary condition `C_q = C_homeo_q` across `Set_Sc` supplies steady arterial oxygen/nutrients at the well-perfused rim, while solving Equation 9.3(2) on `Set_Np` still allows oxygen and glucose to drop steeply inside poorly perfused cores as cells consume them (`-k_bind_q * Amt_q`).
- **Edge case:** When outer tumor cells die (e.g., after early radiation fractions in Step 20c), their `k_bind_O2` drops, allowing oxygen from clamped `Set_Nc` to diffuse deeper into `Set_Np` (reoxygenation).

##### Part B — Category 3 All-Box Local Transport ODE (`MMP`, `acid`, `lysis`, Local Prodrugs)

```text
dAmt_q(t, i) / dt =
    Prod_q(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_homeo_q * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)
```

- **Why this term exists:** Tumor-secreted molecules (`MMP` chewing collagen at the invasive rim, `acid` secreted by glycolytic cells, `lysis` alarms spilled by dying cells) are produced *locally* inside both well-perfused and poorly perfused boxes. If we applied the `Set_Nc` shortcut (`C_q(t, i) = C_q(t, c)`) here, all `MMP` or `lysis` secreted at the well-perfused tumor rim would instantly vanish into the entire body's blood volume.
- **Why this math form:** Solving the local ODE on **every** active box `i` lets `Prod_q(t, i)` build realistic local concentrations even in `Set_Nc`, while the capillary term `-k_vasc_q(i) * (Amt_q(t, i) - C_homeo_q * AV_q(i))` acts as finite-rate blood washout/buffering:
  - *When `C_homeo_q = 0` (`MMP`, `lysis`, local prodrugs):* simplifies to pure washout `-k_vasc_q(i) * Amt_q(t, i)`.
  - *When `C_homeo_q > 0` (`acid`):* arterial blood buffers pH back toward normal physiological baseline `C_homeo_acid` (strongly in well-perfused `Set_Nc`, weakly in hypoxic `Set_Np`).
- **Edge case:** In a well-perfused healthy margin box (`Prod_q = 0`, high `k_vasc_q`), `C_q(t, i)` relaxes smoothly to `C_homeo_q`; in a poorly perfused core (`k_vasc_q ~ 0`, `Prod_q > 0`), `acid` and `lysis` accumulate sharply and diffuse outward across faces into neighboring boxes.

**How the parts interact:** Partitioning `Set_sub` into Categories 1, 2, and 3 lets one unified finite-volume transport engine simultaneously model systemic drugs (Category 1), arterial-clamped hypoxia/starvation gradients (Category 2), and local microenvironmental secretions buffered by blood flow (Category 3) without duplicating transport physics or breaking conservation.

**Symbol Intuition Table (Shared Across Equation 9.5)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `C_homeo_q` | A, B | Fixed physiological arterial blood concentration | Sets arterial supply for Cat. 2 (`O2`/glucose) and blood buffering target for Cat. 3 (`0` for `MMP`/`lysis`, `> 0` for `acid`) |
| `Prod_q(t, i)` | B | Local tissue secretion or death-release source rate (Steps 11, 17) | Directly raises local `C_q(t, i)` above blood baseline; if `0`, box relaxes toward `C_homeo_q` |
| `k_vasc_q(i)` | B | Local capillary washout / buffering speed in box `i` | High in `Set_Nc` (fast washout/pH buffering), low in `Set_Np` (traps acid, MMP, and lysis in core) |
| `k_decay_q` | B | Natural enzymatic breakdown (e.g., TIMP inactivation of MMP, cytokine decay) | Limits how far locally produced signals travel before disappearing; `0` for conserved protons (`acid`) |
| `k_bind_q(i)` | A, B | Local cellular consumption/binding rate | Drives hypoxia/starvation drop-off in `Set_Np` for Cat. 2; optional local uptake sink for Cat. 3 |

---

### Intuition for Step 10: Direct Intratumoral Injection

*[<- Back to Step 10 Equations](#step-10-direct-intratumoral-injection)*

---

#### Equation 10.1: Split Administration, Spatial Depot Weights, Bolus Injection, and Carrier Fluid

**Master equations:**

```text
R_q(t)        = R_q_sys(t) + Sum over i in Set_grid_active(t) of R_q_inj(t, i)
R_q_inj(t, i) = w_inj_q,i * R_q_loc(t)       (with w_inj_q,i >= 0, Sum over i of w_inj_q,i = 1)

Instantaneous bolus at time t0:
Amt_q(t0+, i) = Amt_q(t0-, i) + w_inj_q,i * Dose_q

Carrier liquid inflow into Step 13 fluid balance:
Q_inj_i(t)    = w_inj_q,i * R_vol_inj(t)
```

**High-level structure:** Treat a needle injection as a **finite mass source** (plus its physical carrier liquid) spread across the needle-track boxes, rather than clamping concentration at a fixed value.

##### Part A — Continuous Administration Split & Depot Weights (`R_q_inj` and `w_inj_q,i`)

```text
R_q(t)        = R_q_sys(t) + Sum over i in Set_grid_active(t) of R_q_inj(t, i)
R_q_inj(t, i) = w_inj_q,i * R_q_loc(t)       (w_inj_q,i >= 0, Sum over i of w_inj_q,i = 1)
```

- **Why this term exists:** A patient may receive the same drug intravenously (systemic `R_q_sys`), via slow intratumoral infusion (`R_q_loc`), or both. In real tissue, injected fluid does not stay inside an infinitely thin point; it spreads across a small needle track or depot.
- **Why this math form:**
  - *Source term instead of a fixed concentration clamp:* Clamping `C_q(t, i)` (like Category 2 oxygen in Step 9) would supply infinite drug mass forever. Adding `R_q_inj(t, i)` directly into `dAmt_q / dt` injects an exact, finite mass per unit time.
  - *Normalized weights `Sum w_inj_q,i = 1`:* Guarantees that summing `R_q_inj(t, i)` across all boxes recovers `R_q_loc(t)` identically (zero mass lost or duplicated), while letting a single-box injection (`w_inj_q,i = 1` on one box, `0` elsewhere) and a multi-box needle track share the exact same equation.
- **Edge case:** Setting `R_q_loc(t) = 0` (or `Dose_q = 0`) cleanly reduces Step 10 to standard IV-only therapy (`R_q(t) = R_q_sys(t)`).

##### Part B — Instantaneous Bolus Jump & Physical Carrier Fluid (`Dose_q` and `Q_inj_i`)

```text
Amt_q(t0+, i) = Amt_q(t0-, i) + w_inj_q,i * Dose_q
Q_inj_i(t)    = w_inj_q,i * R_vol_inj(t)
```

- **Why this term exists:** Clinical needle injections often happen over seconds to minutes (a bolus, much faster than a simulation step), and the drug is dissolved in physical liquid (saline/buffer) that transiently raises local tissue fluid pressure.
- **Why this math form:** Adding `w_inj_q,i * Dose_q` directly to `Amt_q` (not `C_q`) ensures the injected drug mass is conserved regardless of box size `V_geom_i` or partition coefficient `K_part_q(i)`. Routing the carrier liquid `Q_inj_i(t) >= 0` into Step 13 *after* the outflow limiter `beta_fl_i` means injecting liquid can never violate the `VolFluid_min_i` floor; instead, it briefly boosts `P_fluid_i`, which then pushes fluid and dissolved drug outward into surrounding tumor boxes via Step 9's convective drag (`Conv_nbr_q`).
- **Edge case:** If a highly concentrated micro-injection has negligible physical liquid volume (`R_vol_inj = 0`), `Q_inj_i = 0` and the drug spreads purely by diffusion and existing interstitial flows.

**How the parts interact:** Because `w_inj_q,i` distributes both the drug mass and its carrier fluid over the exact same depot boxes, the injection volume physically helps drive convection-enhanced spread away from the needle tip while `Sum w_inj_q,i = 1` keeps both drug mass and injected water strictly conserved.

**Symbol Intuition Table (Shared Across Equation 10.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `R_q_sys(t)`, `R_q_loc(t)` | A | Systemic IV infusion rate vs. total local needle infusion rate | Shifts total dose between whole-body blood exposure and tumor-localized exposure |
| `w_inj_q,i` | A, B | Fraction of needle dose and carrier liquid deposited into box `i` | Concentrating `w_inj_q,i` on fewer boxes creates a sharper local peak; `0` means box `i` is outside the needle track |
| `Dose_q` | B | Total drug amount delivered in an instantaneous needle bolus at `t0` | Immediately raises `Amt_q(t0+, i)` and `C_q(t0+, i) = Amt_q / AV_q(i)` inside depot boxes |
| `R_vol_inj(t)`, `Q_inj_i(t)` | B | Total and per-box physical liquid volume rate of the injectate | Higher fluid rate transiently spikes `P_fluid_i` (Step 13), pushing drug outward by convection; `0` turns off carrier-volume pressure |

---

#### Equation 10.2: Local-ODE Depot Set (`Set_loc_q`), Depot Transport, and Central Pool Handoff

**Master equations:**

```text
Active local-ODE set criterion (for depot and affected neighbors):
  i in Set_loc_q   while   | C_q(t, i) - C_q(t, c) | > tol_loc_q

Local depot transport ODE for every i in Set_loc_q:
dAmt_q(t, i) / dt =
    R_q_inj(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_q(t, c) * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)

Central pool handoff for any well-perfused box i in (Set_loc_q intersect Set_Nc):
  On entering Set_loc_q:  AV_q(c) <- AV_q(c) - AV_q(i),   Amt_q(c) <- Amt_q(c) - Amt_q(i)
  On leaving Set_loc_q:   AV_q(c) <- AV_q(c) + AV_q(i),   Amt_q(c) <- Amt_q(c) + Amt_q(i)
```

**High-level structure:** Temporarily suspend the well-perfused uniform-blood shortcut (`C_q(t, i) = C_q(t, c)`) on the needle depot and its immediate halo (`Set_loc_q`), evolve those boxes with full local transport coupled to dynamic blood `C_q(t, c)`, and return them cleanly to the central pool once the local spike washes out.

##### Part A — Dynamic Local-ODE Set (`Set_loc_q` and `tol_loc_q`)

```text
i in Set_loc_q   while   | C_q(t, i) - C_q(t, c) | > tol_loc_q
```

- **Why this term exists:** In Step 9, well-perfused boxes (`Set_Nc`) skip their own ODE by assuming `C_q(t, i) = C_q(t, c)`. If you inject a needle directly into a well-perfused tumor rim box, that shortcut fails completely — it would instantly dilute the needle dose across the entire body's blood volume (`AV_q(c)`), erasing the local concentration peak.
- **Why this math form:** Pulling the depot boxes (and neighbors whose concentrations diverge from blood by more than `tol_loc_q`) into `Set_loc_q` overrides the shortcut *only where and when needed*, keeping the rest of `Set_Nc` fast and cheap to compute. Once washout brings `|C_q(t, i) - C_q(t, c)| <= tol_loc_q`, well-perfused boxes seamlessly revert to the uniform central pool.
- **Edge case:** Smaller `tol_loc_q` tracks the fading tail of the local depot longer at slightly higher ODE cost; poorly perfused boxes (`Set_Np`) already run their own local ODE anyway, so `Set_loc_q` only changes ODE count on `Set_Nc` boxes.

##### Part B — Local Depot ODE Coupled to Dynamic Blood (`C_q(t, c)`)

```text
dAmt_q(t, i) / dt =
    R_q_inj(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_q(t, c) * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)
```

- **Why this term exists:** Even though this ODE looks nearly identical to Step 9's Category 3 endogenous ODE, an injected Category 1 drug washes into the **real dynamic bloodstream** and circulates to the rest of the body rather than vanishing into a fixed zero baseline.
- **Why this math form:** Notice the crucial difference inside the capillary term: it uses `-k_vasc_q(i) * (Amt_q(t, i) - C_q(t, c) * AV_q(i))` with **dynamic** `C_q(t, c)` instead of a clamped `C_homeo_q`. Immediately after injection, `C_q(t, i) >> C_q(t, c)`, so the drug acts strongly in the depot while gradually washing into blood `c` at rate `k_vasc_q(i)` (faster in well-perfused rim depots, slower in poorly perfused cores) and spreading across neighbor faces by diffusion (`k_diff_q`) and fluid drag (`Conv_nbr_q`).
- **Edge case:** For bulky antibodies (`anti_PD1`, `anti_CTLA4`) injected intratumorally, low `k_vasc_q` and `D_eff_q` keep concentration high inside the tumor while systemic blood `C_q(t, c)` stays low — directly explaining why intratumoral immunotherapy triggers far less autoimmune organ damage (`DmgRate_irAE_org` in Step 15b) than IV dosing.

##### Part C — Exact Volume & Mass Conservation Handoff with Central Pool `c`

```text
On entering Set_loc_q (for i in Set_Nc):  AV_q(c) <- AV_q(c) - AV_q(i),   Amt_q(c) <- Amt_q(c) - Amt_q(i)
On leaving  Set_loc_q (for i in Set_Nc):  AV_q(c) <- AV_q(c) + AV_q(i),   Amt_q(c) <- Amt_q(c) + Amt_q(i)
```

- **Why this term exists:** Because central pool `c` equals `c_non U (Set_Nc \ Set_loc_q)`, leaving a depot box's volume and mass inside `AV_q(c)` and `Amt_q(t, c)` while also solving its own ODE in `Set_loc_q` would double-count that box and violate mass conservation.
- **Why this math form:** Subtracting `AV_q(i)` and `Amt_q(t, i)` on entry cleanly separates box `i` from `c` without changing `C_q(t, c)` (since `Amt_q(i) / AV_q(i) = C_q(t, c)` before injection). While `i` stays in `Set_loc_q`, its exact opposite capillary washout, shared-face diffusion, and convective fluxes enter `dAmt_q(t, c) / dt` in Step 9 (Equation 9.4). Adding `AV_q(i)` and `Amt_q(t, i)` back on exit preserves total body mass identically.
- **Edge case:** Total injected drug always satisfies exact global accounting: `Sum of injected dose = drug in tumor boxes + drug in (c, p_body) + eliminated + decayed/bound`.

**How the parts interact:** Parts A, B, and C turn direct intratumoral injection into a seamless local zoom lens on top of Step 9's PK engine: the moment a needle hits the tumor, `Set_loc_q` peels only the affected boxes off the central shortcut (and triggers Step 14 octree splitting if those boxes are coarse), tracks the sharp depot peak and slow systemic spillover with zero mass leak, and folds the boxes back into `c` once equilibrium returns.

**Symbol Intuition Table (Shared Across Equation 10.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Set_loc_q` | A, B, C | Active set of depot and halo boxes running individual local ODEs for `q` | Larger `Set_loc_q` captures a wider local concentration halo around the needle; empty when no local peak remains |
| `tol_loc_q` | A | Concentration gap threshold for a well-perfused box to exit `Set_loc_q` | Smaller `tol_loc_q` gives tighter accuracy before rejoining `c`; larger values fold boxes back into `c` sooner |
| `k_vasc_q(i)` | B | Local capillary washout speed draining the needle depot into blood `c` | Higher values flush injected drug out of the tumor into blood faster (higher systemic spillover, shorter local peak) |
| `C_q(t, c)` | A, B | Dynamic systemic blood concentration (not clamped to `C_homeo_q`) | Rises as depot washes out; governs systemic side effects (Step 15) and sets equilibrium floor for depot washout |
| `AV_q(i)`, `AV_q(c)` | C | Apparent distribution volumes of depot box `i` and central pool `c` | Subtracting `AV_q(i)` from `AV_q(c)` on entry (and restoring on exit) keeps `C_q(t, c)` and total mass exact |

---

### Intuition for Step 11: Tissue Volume Bookkeeping, Cell Swelling, and Debris Clearance

*[<- Back to Step 11 Equations](#step-11-tissue-volume-bookkeeping-cell-swelling-and-debris-clearance)*

---

#### Equation 11.1: Mutually Exclusive Physical Volume Budget and Cellular Volume (`V_phys_i`, `VolCell_i`)

```text
V_phys_i(t)  = VolCell_i(t) + VolECM_i(t) + VolFluid_i(t) + VolDead_i(t) + VolOther_i(t)

VolCell_i(t) = ( Sum over s in Set_live of [ N_i,s(t) * cellSize_i,s(t) ] )
             + Mac_i(t) * cellSize_Mac
             + ( E_iA(t) + E_iX(t) ) * cellSize_T
             + ( E_CAR_iA(t) + E_CAR_iX(t) ) * cellSize_CAR
```

**Core idea:** A fixed 3D box's physical tissue volume is the sum of five strictly non-overlapping physical compartments, so water, cells, matrix, and debris are never double-counted and MRI-visible tumor volume reflects more than just cancer cell counts.

**Why it is shaped this way:**
- **Five mutually exclusive buckets in `V_phys_i`:** Water bound inside collagen belongs strictly to `VolECM_i`, free interstitial water belongs strictly to `VolFluid_i`, living vessel-wall endothelial cells belong to `VolCell_i` while the hollow blood-vessel interior (lumen) belongs to `VolOther_i`, and dead uncleared carcasses sit in `VolDead_i` until cleared. Keeping the buckets disjoint makes physical pressure (`V_phys_i / V_geom_i` in Step 13) and solid packing (Step 12) exact.
- **Including continuous immune pools in `VolCell_i`:** Adding `Mac_i`, `E_iA + E_iX`, and `E_CAR_iA + E_CAR_iX` directly into `VolCell_i` (while keeping them excluded from integer `Set_live`) ensures that heavy T-cell, macrophage, or CAR-T infiltration physically takes up space and raises pressure — naturally reproducing clinical **pseudoprogression** (a tumor temporarily swelling on MRI because immune cells flooded in, even as cancer cells are dying).
- **State-specific `cellSize_i,s(t)`:** Multiplying each live state `s` by its own local size lets swollen high-damage cells, large senescent cells, and compact immune cells occupy different amounts of space inside the same box.

**Extreme-case checks:**
- *When treatment kills cancer cells rapidly while immune cells rush in:* `N_i,s * cellSize_i,s` drops, but `VolDead_i` and immune volume jump, so `V_phys_i` shrinks much more slowly than live cancer cell count.
- *When no extra acellular structures are tracked:* Setting `VolOther_i(t) = 0` leaves the four core tissue phases intact.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `V_phys_i(t)` | Total physical volume of all tissue material currently inside box `i` | Exceeding `V_geom_i` raises `P_fluid_i` (Step 13) and drives fluid/cells outward; dropping below draws tissue/fluid inward |
| `VolCell_i`, `VolECM_i`, `VolDead_i`, `VolOther_i` | The four solid / non-free-fluid physical volume components | Raising any of these increases `phi_solid_i`, tightening contact inhibition and raising `P_solid_i` (Step 12) |
| `VolFluid_i(t)` | Free interstitial water volume (excluding ECM-bound water) | Acts as the water reservoir for cell swelling and mitosis, and carries convective drug flow |
| `cellSize_i,s(t)` | Current average individual volume of integer state `s` in box `i` | Dynamic per box and state so drug-induced swelling or osmotic shrinkage directly changes `VolCell_i` |
| `cellSize_Mac`, `cellSize_T`, `cellSize_CAR` | Individual physical volumes of macrophages, T cells, and CAR-T cells | Governs how much physical swelling (pseudoprogression) an immune influx creates |

---

#### Equation 11.2: Dynamic Cell Swelling and Shrinkage (`targetCellSize_i,s`, `cellSize_i,s_raw`)

**Master equations:**

```text
cellEffect_i,s(t)        = Sum over q in Set_sub of
                           [ beta_vol_s,q * ( C_q(t, i) / (K_vol_s,q + C_q(t, i)) - C_ref_q / (K_vol_s,q + C_ref_q) ) ]
targetCellSize_i,s(t)    = baseCellSize_s * exp( cellEffect_i,s(t) )

cellSize_i,s_raw(t + dt) = cellSize_i,s(t)
                         + ( targetCellSize_i,s(t) - cellSize_i,s(t) ) * ( 1 - exp( -dt / tau_vol_s ) )
```

**High-level structure:** First compute the equilibrium cell size `targetCellSize_i,s` dictated by local drug and osmotic concentrations (Part A), then move the cell's current volume smoothly toward that target over step `dt` with a realistic response lag (Part B).

##### Part A — Centered Saturating Effect and Exponential Target Volume

```text
cellEffect_i,s(t)     = Sum over q in Set_sub of
                        [ beta_vol_s,q * ( C_q(t, i) / (K_vol_s,q + C_q(t, i)) - C_ref_q / (K_vol_s,q + C_ref_q) ) ]
targetCellSize_i,s(t) = baseCellSize_s * exp( cellEffect_i,s(t) )
```

- **Why this term exists:** Dying or stressed cells rarely stay fixed in size — membrane-disrupting toxins and hypoxia cause osmotic swelling (oncosis before necrosis), while other drugs or hyperosmotic shifts cause shrinkage.
- **Why this math form:**
  - *Michaelis-Menten saturation `C_q / (K_vol + C_q)`:* Bounds each substance's swelling or shrinking influence so extreme drug concentrations cannot blow up a cell to infinite volume.
  - *Reference centering `- C_ref_q / (K_vol + C_ref_q)`:* Ensures that when all substances sit at their normal reference levels (`C_q = C_ref_q`), `cellEffect_i,s = 0` and `targetCellSize_i,s = baseCellSize_s` identically.
  - *Exponential scaling `baseCellSize_s * exp(...)`:* Guarantees `targetCellSize_i,s > 0` strictly (a cell can never shrink to zero or negative volume even when multiple shrinking agents combine with `beta_vol_s,q < 0`).
- **Edge case:** Setting `beta_vol_s,q = 0` for all `q` turns off dynamic swelling and locks `targetCellSize_i,s = baseCellSize_s`.

##### Part B — Exact Exponential Relaxation Lag (`cellSize_i,s_raw`)

```text
cellSize_i,s_raw(t + dt) = cellSize_i,s(t)
                         + ( targetCellSize_i,s(t) - cellSize_i,s(t) ) * ( 1 - exp( -dt / tau_vol_s ) )
```

- **Why this term exists:** Water takes physical time to cross a cell membrane; cells do not snap instantaneously to a new volume the millisecond a drug bolus arrives.
- **Why this math form:** This is the exact analytical solution to the first-order relaxation ODE `d(cellSize)/dt = (targetCellSize - cellSize) / tau_vol_s` over `[t, t + dt]`. Because `1 - exp(-dt / tau_vol_s)` lies strictly in `(0, 1)`, the updated size is always a convex blend between the old size and the target — it can never overshoot or oscillate, even if `dt` is larger than `tau_vol_s` (unlike naive Euler stepping `dt / tau_vol_s`, which blows up when `dt > tau_vol_s`).
- **Edge case:** When `tau_vol_s << dt` (very fast osmosis), `1 - exp(-dt / tau_vol_s) -> 1` and `cellSize_i,s_raw` reaches `targetCellSize_i,s` within one step; when `tau_vol_s >> dt`, volume drifts slowly over many steps.

**How the parts interact:** Part A sets a strictly positive, bounded biological destination, Part B moves the cell smoothly toward that destination without numerical overshoot, and Equation 11.4 then caps the `_raw` result against available free interstitial water so swelling never creates water out of thin air.

**Symbol Intuition Table (Shared Across Equation 11.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `baseCellSize_s` | A | Reference volume of state `s` under baseline conditions (`C_q = C_ref_q`) | Directly scales equilibrium cell size |
| `beta_vol_s,q` | A | Swelling (`> 0`) or shrinking (`< 0`) strength of substance `q` on state `s` | Larger magnitude drives stronger volume change; `0` means `q` does not change cell size |
| `K_vol_s,q` | A | Half-maximal concentration for substance `q`'s volume effect | Higher `K_vol_s,q` delays swelling/shrinkage until higher concentrations are reached |
| `C_ref_q` | A | Baseline reference concentration of substance `q` | Defines the neutral concentration where `q` contributes `0` to `cellEffect_i,s` |
| `tau_vol_s` | B | Characteristic time constant for osmotic water adjustment | Larger `tau_vol_s` creates a slower, smoother volume lag; near `0` causes near-instant adjustment |

---

#### Equation 11.3: Extracellular Matrix (ECM) Remodeling and MMP Degradation

**Master equations:**

```text
ECMsynth_i(t)    = Sum over s in Set_live of [ ecmProd_s * N_i,s(t) ]
Prod_MMP(t, i)   = ( Sum over s in Set_live of [ p_mmp_s * N_i,s(t) ] ) + p_mmp_Mac * Mac_i(t)

ECMdegCoeff_i(t) = ( k_deg_0 + k_deg_max * h_MMP(t, i) )
                 * exp( Sum over q in Set_sub with q != MMP of [ beta_deg_q * dh_q(t, i) ] )

If ECMdegCoeff_i(t) > 0:
  ECMamt_i(t + dt) = ECMamt_i(t) * exp( -ECMdegCoeff_i(t) * dt )
                   + ( ECMsynth_i(t) / ECMdegCoeff_i(t) ) * ( 1 - exp( -ECMdegCoeff_i(t) * dt ) )
Else:
  ECMamt_i(t + dt) = ECMamt_i(t) + ECMsynth_i(t) * dt

VolECM_i(t + dt) = ECMamt_i(t + dt) * ECMspecVol_i
```

**High-level structure:** Live cells continuously build collagen scaffold (`ECMsynth_i`) while secreting matrix-chewing enzymes (`Prod_MMP`) that accelerate scaffold breakdown (`ECMdegCoeff_i`); an exact exponential update evolves dry scaffold mass without ever going negative, then converts it to hydrated physical volume.

##### Part A — Cellular ECM Synthesis and MMP Enzyme Secretion

```text
ECMsynth_i(t)  = Sum over s in Set_live of [ ecmProd_s * N_i,s(t) ]
Prod_MMP(t, i) = ( Sum over s in Set_live of [ p_mmp_s * N_i,s(t) ] ) + p_mmp_Mac * Mac_i(t)
```

- **Why this term exists:** Fibroblasts and tumor cells actively deposit dense fibrotic stroma (`ecmProd_s`) that traps drugs and immune cells, while invasive tumor clones, stromal cells, and macrophages secrete MMPs (`p_mmp_s`, `p_mmp_Mac`) to chew pathways open for migration and invasion.
- **Why this math form:** Summing per-cell production linearly across local cell counts makes both `ECMsynth_i` and `Prod_MMP` extensive (strictly conserved when boxes split or merge in Step 14). Routing `Prod_MMP` into Step 9's Category 3 PK ODE lets MMP enzymes diffuse slightly into neighboring healthy-margin boxes ahead of the invading tumor front.
- **Edge case:** In an empty necrotic core (`N_i,s = 0`, `Mac_i = 0`), both synthesis and MMP secretion drop to `0`, leaving denatured collagen scaffold sitting in place until enzymes diffuse in or spontaneous turnover clears it.

##### Part B — Effective ECM Degradation Rate (`ECMdegCoeff_i`)

```text
ECMdegCoeff_i(t) = ( k_deg_0 + k_deg_max * h_MMP(t, i) )
                 * exp( Sum over q in Set_sub with q != MMP of [ beta_deg_q * dh_q(t, i) ] )
```

- **Why this term exists:** Collagen breaks down slowly on its own (`k_deg_0`), much faster when MMP enzymes are present (`k_deg_max * h_MMP`), and its breakdown speed is modulated by the surrounding microenvironment (for example, acidic tissue boosts protease activity with `beta_deg_acid > 0`, while an MMP-inhibitor drug suppresses it with `beta_deg_drug < 0`).
- **Why this math form:** Putting `k_deg_max * h_MMP` additively beside `k_deg_0` allows MMP to drive degradation even if spontaneous turnover `k_deg_0 = 0`, while multiplying by `exp(Sum beta_deg_q * dh_q)` keeps `ECMdegCoeff_i >= 0` strictly under strong inhibitors. Using centered `dh_q` (from Step 7a) ensures normal healthy oxygen, glucose, and arterial pH contribute `0` inside the exponent so `k_deg_0` stays unshifted at healthy baseline.
- **Edge case:** With no MMP (`h_MMP = 0`) and healthy blood chemistry (`dh_q = 0`), degradation equals `k_deg_0` cleanly.

##### Part C — Exact Non-Negative Exponential Update & Hydrated Volume

```text
If ECMdegCoeff_i(t) > 0:
  ECMamt_i(t + dt) = ECMamt_i(t) * exp( -ECMdegCoeff_i(t) * dt )
                   + ( ECMsynth_i(t) / ECMdegCoeff_i(t) ) * ( 1 - exp( -ECMdegCoeff_i(t) * dt ) )
Else:
  ECMamt_i(t + dt) = ECMamt_i(t) + ECMsynth_i(t) * dt

VolECM_i(t + dt) = ECMamt_i(t + dt) * ECMspecVol_i
```

- **Why this term exists:** A naive Euler update (`ECMamt + (ECMsynth - ECMdegCoeff * ECMamt) * dt`) can overshoot below zero if MMP spikes hard inside a box (`ECMdegCoeff * dt > 1`).
- **Why this math form:** This is the exact closed-form solution to `d(ECMamt)/dt = ECMsynth - ECMdegCoeff * ECMamt` over `[t, t + dt]` (with an explicit `Else` branch preventing `0 / 0` when `ECMdegCoeff = 0`). It smoothly relaxes `ECMamt_i` toward its local steady state `ECMsynth_i / ECMdegCoeff_i` and is mathematically guaranteed to stay `>= 0` for any `dt > 0`. Multiplying dry mass by `ECMspecVol_i` accounts for both collagen fibers and their bound structural water in one step.
- **Edge case:** When synthesis stops (`ECMsynth_i = 0`) and MMP is active, `ECMamt_i` decays exponentially as `ECMamt_i(t) * exp(-ECMdegCoeff_i * dt)`, smoothly opening physical space (`phi_ecm_i -> 0`) for cell crawling (Step 12) and T-cell / CAR-T entry (Steps 18–19).

**How the parts interact:** ECM forms a two-way spatial feedback loop: fibroblasts lay down matrix that blocks cell crawling (`c_ecm_mig_s`) and immune entry (`c_ecm_T`, `c_ecm_CAR`), while invasive tumor cells and macrophages secrete MMP (amplified by core acidosis) to digest that matrix and clear a path outward.

**Symbol Intuition Table (Shared Across Equation 11.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `ecmProd_s` | A | Dry collagen/ECM synthesis rate per cell of state `s` | High for fibroblasts (builds desmoplastic stroma); `0` for non-matrix-producing states |
| `p_mmp_s`, `p_mmp_Mac` | A | MMP enzyme secretion rates per live cell `s` and per macrophage | Raises `C_MMP(t, i)` (Step 9 Cat. 3), accelerating scaffold breakdown and invasion |
| `k_deg_0`, `k_deg_max` | B | Spontaneous ECM turnover rate and peak MMP-driven degradation rate | Higher values lower steady-state ECM density `ECMsynth / ECMdegCoeff`; if both `0`, ECM never degrades |
| `beta_deg_q` | B | Microenvironmental/drug modulation of ECM degradation (`q != MMP`) | Positive for acid (faster breakdown); negative for MMP-inhibitor drugs (protects scaffold) |
| `ECMspecVol_i` | C | Physical hydrated volume (dry scaffold + bound water) per unit dry ECM | Converts conserved dry mass `ECMamt_i` into space-occupying `VolECM_i` without double-counting `VolFluid_i` |

---

#### Equation 11.4: Interstitial Fluid Balance, Mitosis Water Draw, and Swelling Floor Cap

**Master equations:**

```text
VolFluid_i(t + dt) = VolFluid_i(t)
                   + ( netFluidEx_i(t) - cellWaterShift_i(t) - mitosisWaterRate_i(t) + deathWaterRate_i(t) ) * dt

Mitotic water draw & priority cap:
  dV_mitosis_raw_i       = ( Sum over s in Set_live of [ (Birth_i,s(t + dt) - DivParent_i,s(t + dt)) * cellSize_i,s(t) ] )
                         + ( Prolif_T_i(t) * cellSize_T + Prolif_CAR_i(t) * cellSize_CAR ) * dt
  dV_mitosis_water_req_i = f_water_div * max( 0, dV_mitosis_raw_i )
  dV_fluid_pre_i         = max( 0, VolFluid_i(t) + ( netFluidEx_i(t) + deathWaterRate_i(t) ) * dt - VolFluid_min_i )
  dV_mitosis_water_i     = min( dV_mitosis_water_req_i, dV_fluid_pre_i )
  mitosisWaterRate_i(t)  = dV_mitosis_water_i / dt

Asymmetric swelling cap (when dV_swell_req_i > dV_avail_i = dV_fluid_pre_i - dV_mitosis_water_i):
  dV_pos_i      = Sum over s with dV_i,s_raw > 0 of [ N_i,s_local(t + dt) * dV_i,s_raw ]
  dV_neg_i      = Sum over s with dV_i,s_raw < 0 of [ N_i,s_local(t + dt) * (-dV_i,s_raw) ]
  alpha_swell_i = min( 1, ( dV_avail_i + dV_neg_i ) / dV_pos_i )

  For dV_i,s_raw > 0:   cellSize_i,s(t + dt) = cellSize_i,s(t) + alpha_swell_i * dV_i,s_raw
  For dV_i,s_raw <= 0:  cellSize_i,s(t + dt) = cellSize_i,s_raw(t + dt)

cellWaterShift_i(t) = ( 1 / dt ) * Sum over s in Set_live of [ N_i,s_local(t + dt) * ( cellSize_i,s(t + dt) - cellSize_i,s(t) ) ]
```

**High-level structure:** `New free fluid = Old free fluid + (Part A: External exchange & death release) - (Part B: Capped water drawn by cell division) - (Part C: Capped net water drawn by osmotic cell swelling)`, structured so free water can never drop below its physical minimum `VolFluid_min_i`.

##### Part A — Four-Way Interstitial Fluid Volume Balance

```text
VolFluid_i(t + dt) = VolFluid_i(t)
                   + ( netFluidEx_i(t) - cellWaterShift_i(t) - mitosisWaterRate_i(t) + deathWaterRate_i(t) ) * dt
```

- **Why this term exists:** Free interstitial water is conserved physically inside the box — water entering a swelling or dividing cell must leave the free fluid, and water spilled by a shrinking or lysing dead cell must return to the free fluid.
- **Why this math form:** Sign conventions follow exact physical conservation: external inflow (`netFluidEx_i`, Step 13) and water spilled by dying cells (`deathWaterRate_i`, Eq. 11.5) *add* to free fluid; osmotic swelling (`cellWaterShift_i > 0`) and new divided cell volume (`mitosisWaterRate_i >= 0`) *subtract* from free fluid. Because Step 13's `beta_fl_i` limiter already guarantees `VolFluid_i(t) + netFluidEx_i(t) * dt >= VolFluid_min_i` and `deathWaterRate_i >= 0`, the pre-swelling budget `dV_fluid_pre_i` is guaranteed non-negative.
- **Edge case:** When cells shrink (`cellWaterShift_i < 0`), subtracting a negative rate adds released cellular water back into `VolFluid_i`.

##### Part B — Mitosis Water Uptake (`dV_mitosis_water_i`)

```text
dV_mitosis_raw_i       = ( Sum over s in Set_live of [ (Birth_i,s(t + dt) - DivParent_i,s(t + dt)) * cellSize_i,s(t) ] )
                       + ( Prolif_T_i(t) * cellSize_T + Prolif_CAR_i(t) * cellSize_CAR ) * dt
dV_mitosis_water_req_i = f_water_div * max( 0, dV_mitosis_raw_i )
dV_mitosis_water_i     = min( dV_mitosis_water_req_i, dV_fluid_pre_i )
```

- **Why this term exists:** When 1 parent divides into 2 full-sized daughters (or when T cells / CAR-T cells proliferate locally), one extra cell's worth of physical volume is created. Without deducting its water fraction from `VolFluid_i`, mitosis would manufacture water out of nothing.
- **Why this math form:** Subtracting `DivParent_i,s` from `Birth_i,s` counts only the *net* new cell volume (`2 daughters - 1 parent = +1 cell`), multiplied by the water fraction `f_water_div in (0, 1]` (`1` for strict local water conservation; `~0.7-0.8` when dry biomass accretion from nutrients is treated separately). Capping at `dV_fluid_pre_i` ensures even a sudden stochastic burst of divisions can never drain `VolFluid_i` below `VolFluid_min_i`.
- **Edge case:** Because `VolFluid_i` is bounded below by `VolFluid_min_i`, any leftover free water `dV_avail_i = dV_fluid_pre_i - dV_mitosis_water_i >= 0` is handed cleanly to Part C.

##### Part C — Asymmetric Osmotic Swelling Cap (`alpha_swell_i`)

```text
dV_pos_i      = Sum over s with dV_i,s_raw > 0 of [ N_i,s_local(t + dt) * dV_i,s_raw ]
dV_neg_i      = Sum over s with dV_i,s_raw < 0 of [ N_i,s_local(t + dt) * (-dV_i,s_raw) ]
alpha_swell_i = min( 1, ( dV_avail_i + dV_neg_i ) / dV_pos_i )
```

- **Why this term exists:** If many cells try to swell simultaneously inside a tightly packed box with very little free water left, unconstrained swelling would pull `VolFluid_i(t + dt)` negative.
- **Why this math form:**
  - *Why scale ONLY swelling states (`dV_i,s_raw > 0`):* Shrinking cells (`dV_i,s_raw < 0`) are *donating* water `dV_neg_i` back to the free fluid, which actually *helps* other cells swell. Therefore, shrinking states run unthrottled while swelling states share the combined pool `dV_avail_i + dV_neg_i` proportionally via `alpha_swell_i`.
  - *Zero division-by-zero guarantee:* This capping branch only triggers when `dV_swell_req_i = dV_pos_i - dV_neg_i > dV_avail_i >= 0`, which strictly implies `dV_pos_i > dV_avail_i + dV_neg_i >= 0` — so `dV_pos_i` is strictly positive and `alpha_swell_i` lies strictly in `[0, 1)`.
  - *Exact lower-bound closure:* Plugging the capped sizes back into `cellWaterShift_i * dt` yields `alpha_swell_i * dV_pos_i - dV_neg_i = dV_avail_i`, which sets `VolFluid_i(t + dt) = VolFluid_min_i` exactly (never below).
- **Edge case:** In well-hydrated boxes (`dV_swell_req_i <= dV_avail_i`), capping never activates (`alpha_swell_i = 1`) and every cell hits its unconstrained `cellSize_i,s_raw`.

**How the parts interact:** Together with Step 13's `beta_fl_i` outflow limiter, Parts A–C form a mathematically airtight positivity proof: external fluid drainage can never breach `VolFluid_min_i`, mitosis draw can never breach `VolFluid_min_i`, and osmotic swelling can never breach `VolFluid_min_i` — all while conserving every drop of intracellular and interstitial water.

**Symbol Intuition Table (Shared Across Equation 11.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `VolFluid_min_i` | A, B | Minimum non-drainable free interstitial water floor in box `i` | Higher floor protects minimum hydration space and lowers available water `dV_fluid_pre_i`; `0` allows full drainage |
| `f_water_div` | B | Fraction of newly divided cell volume drawn from free interstitial water | `1` enforces strict local volume conservation; `0.7-0.8` leaves `20-30%` for dry biomass accretion |
| `dV_fluid_pre_i`, `dV_avail_i` | B, C | Water available above floor before mitosis, and remaining water for swelling | When `0`, cells cannot draw extra net water (only water donated by shrinking cells `dV_neg_i`) |
| `dV_pos_i`, `dV_neg_i` | C | Total water requested by swelling states vs. total water donated by shrinking states | Larger `dV_neg_i` raises `alpha_swell_i`, letting swelling cells recycle water released by shrinking neighbors |
| `alpha_swell_i` | C | Proportional throttling factor applied exclusively to swelling cell states | `1` means unconstrained swelling; `0` freezes swelling completely while still allowing shrinkage |

---

#### Equation 11.5: Death-Mode Solid Debris and Water Release Split (`VolDead_inflow_i`, `deathWaterRate_i`)

```text
VolDead_inflow_i(t + dt) = Sum over s in Set_live, mode of
                           [ gamma_debris(s, mode) * TrueDeath_i,s(t + dt, mode) * cellSize_i,s(t) ]

deathWaterRate_i(t)      = ( 1 / dt ) * Sum over s in Set_live, mode of
                           [ ( 1 - gamma_debris(s, mode) ) * TrueDeath_i,s(t + dt, mode) * cellSize_i,s(t) ]
```

**Core idea:** When a cell truly dies, its pre-death physical volume splits cleanly into two pieces that sum back to `100%`: solid uncleared carcass (`VolDead_inflow_i`) plus intracellular water spilled back into the interstitial fluid (`deathWaterRate_i * dt`).

**Why it is shaped this way:**
- **Using `TrueDeath_i,s` strictly (excluding dividing parents):** In Step 8, a dividing parent disappears from its old state to make two daughters — it did *not* die. Using `TrueDeath_i,s` guarantees dividing cells never create fake dead debris or release lysis water.
- **Pathway-specific fraction `gamma_debris(s, mode) in (0, 1]`:** Different death pathways leave very different debris footprints. Neat **apoptosis** condenses into compact apoptotic bodies (`gamma_debris ~ 0.45-0.70`), whereas messy **necrosis** ruptures the plasma membrane and dumps most of its intracellular water out immediately (`gamma_debris ~ 0.25-0.40`). Any pre-death necrotic swelling is already accounted for inside `cellSize_i,s(t)` while the cell was still alive, so `gamma_debris` never needs to exceed `1`.
- **Exact instantaneous volume conservation:** Adding `VolDead_inflow_i + deathWaterRate_i * dt` cancels `gamma_debris` and `(1 - gamma_debris)`, giving `Sum over s, mode of TrueDeath_i,s * cellSize_i,s(t)` identically — zero volume is created or lost at the instant of death, and `deathWaterRate_i >= 0` strictly (never threatens `VolFluid_min_i`).

**Extreme-case checks:**
- *Simpler first-order mode (`gamma_debris = 1`):* `deathWaterRate_i = 0` and the entire dead cell volume enters `VolDead_i` until cleared.
- *Massive sudden necrosis (e.g., cryoablation in Step 20b):* Low `gamma_debris(ablation_necrosis)` immediately floods `VolFluid_i` with released water (`deathWaterRate_i`), spiking local fluid pressure `P_fluid_i` and edema just like real clinical ablation.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `TrueDeath_i,s(t + dt, mode)` | Integer count of state `s` cells that truly died via pathway `mode` | Scales both debris buildup and water release linearly; excludes dividing parent cells |
| `cellSize_i,s(t)` | Pre-death physical volume of state `s` in box `i` | Swollen pre-necrotic cells deposit proportionally more debris and water on rupture |
| `gamma_debris(s, mode)` | Fraction of dead cell volume remaining as solid uncleared debris | Closer to `1` packs more solid debris into `VolDead_i`; closer to `0` spills more water into `VolFluid_i` |
| `VolDead_inflow_i`, `deathWaterRate_i` | New solid debris volume entering `VolDead_i` and water rate entering `VolFluid_i` | Always sum to exact pre-death cell volume (`VolDead_inflow_i + deathWaterRate_i * dt`) |

---

#### Equation 11.6: Macrophage Dynamics (`dMac_i / dt`) and Saturable Debris Clearance (`k_phag_i`, `VolDead_i`)

**Master equations:**

```text
phi_dead_i(t) = VolDead_i(t) / V_geom_i

d_Mac_chemo(C_vec_i(t)) = max( 0, Sum over q in Set_sub of [ Add_Mac_q * h_Mac_q(t, i) ]
                                  + Sum over q < r in Set_sub of [ Add_Mac_int_q,r * h_Mac_q(t, i) * h_Mac_r(t, i) ] )

dMac_i / dt = s_Mac_i * ( W_marrow(t) / W_marrow0 ) * V_geom_i
              * ( 1 + eta_Mac * ( phi_dead_i(t) / (phi_rec_Mac + phi_dead_i(t)) ) + eta_Mac_lys * h_lysis(t, i) )
            - ( d_Mac0 + d_Mac_chemo(C_vec_i(t)) ) * Mac_i(t)

k_phag_i(t)  = ( c_phag * Mac_i(t) ) / ( phi_m50 * V_geom_i + VolDead_i(t) )
k_clear_i(t) = k_auto_i + k_phag_i(t)

VolDead_i(t + dt) = VolDead_i(t) * exp( -k_clear_i(t) * dt ) + VolDead_inflow_i(t + dt)
```

**High-level structure:** Blood supplies cleanup macrophages scaled by bone-marrow health and dead-tissue alarms while chemotherapy suppresses them (Part A); those macrophages eat dead debris at a speed-limited Michaelis-Menten rate (Part B); and an exact exponential update clears old debris while adding new deaths without ever going negative (Part C).

##### Part A — Macrophage Recruitment, Marrow Coupling, and Chemo Suppression (`dMac_i / dt`)

```text
dMac_i / dt = s_Mac_i * ( W_marrow(t) / W_marrow0 ) * V_geom_i
              * ( 1 + eta_Mac * ( phi_dead_i(t) / (phi_rec_Mac + phi_dead_i(t)) ) + eta_Mac_lys * h_lysis(t, i) )
            - ( d_Mac0 + d_Mac_chemo(C_vec_i(t)) ) * Mac_i(t)
```

- **Why this term exists:** Cleanup macrophages (`Mac_i`) must arrive from the bloodstream when tumor cells die, but severe chemotherapy hits them twice: by suppressing bone-marrow monocyte supply (`W_marrow / W_marrow0`, Step 15a) and by directly killing local tissue macrophages (`d_Mac_chemo`).
- **Why this math form:**
  - *`s_Mac_i * V_geom_i` with dimensionless `phi_dead_i`:* Making influx proportional to `V_geom_i` and recruitment a function of the volume fraction `phi_dead_i = VolDead_i / V_geom_i` guarantees exact **octree invariance** — splitting 1 box into 8 divides `Mac_i` and its influx cleanly by 8 with zero change in macrophage density.
  - *Saturating recruitment `phi_dead_i / (phi_rec_Mac + phi_dead_i)` plus `eta_Mac_lys * h_lysis`:* Captures both local dead-debris sensing and fast-diffusing DAMP/chemokine recruitment (Step 17c) without letting recruitment explode to infinity.
  - *Additive chemo loss `-(d_Mac0 + d_Mac_chemo) * Mac_i`:* Keeps `Mac_i >= 0` strictly and includes optional 2-way drug synergy/antagonism (`max(0, ...)`) matching Step 7.
- **Edge case:** During deep chemo-induced neutropenia (`W_marrow -> 0`) plus high local chemo (`d_Mac_chemo` large), `Mac_i` collapses and dead cores linger uncleared until marrow recovers.

##### Part B — Scale-Invariant Saturable Phagocytosis (`k_phag_i`)

```text
k_phag_i(t) = ( c_phag * Mac_i(t) ) / ( phi_m50 * V_geom_i + VolDead_i(t) )
            = ( c_phag * ( Mac_i(t) / V_geom_i ) ) / ( phi_m50 + phi_dead_i(t) )
```

- **Why this term exists:** Macrophages are physical garbage trucks with a finite eating capacity (`c_phag` volume per macrophage per unit time). After a huge chemo kill or thermal ablation, a small number of macrophages cannot instantaneously digest millions of dead cells.
- **Why this math form:**
  - *Why `VolDead_i` sits in the denominator:* Total phagocytic volume cleared per unit time is `k_phag_i * VolDead_i = (c_phag * Mac_i * VolDead_i) / (phi_m50 * V_geom_i + VolDead_i)`. Dividing by `VolDead_i` gives the fractional rate `k_phag_i`. When debris is huge (`VolDead_i >> phi_m50 * V_geom_i`), `VolDead_i` cancels out of `k_phag_i * VolDead_i`, capping total clearance strictly at `c_phag * Mac_i` so dead cores realistically pile up.
  - *Why `phi_m50 * V_geom_i` instead of a plain constant `K_m`:* Factoring `V_geom_i` out of numerator and denominator turns `k_phag_i` purely into a function of intensive densities (`Mac_i / V_geom_i` and `phi_dead_i`), guaranteeing that splitting or merging octree boxes never alters how fast debris clears.
- **Edge case:** When debris is small (`phi_dead_i << phi_m50`), `k_phag_i` simplifies cleanly to `(c_phag / phi_m50) * (Mac_i / V_geom_i)` — first-order clearance proportional to macrophage density.

##### Part C — Parallel Clearance and Exact Non-Negative Debris Update (`VolDead_i`)

```text
k_clear_i(t)      = k_auto_i + k_phag_i(t)
VolDead_i(t + dt) = VolDead_i(t) * exp( -k_clear_i(t) * dt ) + VolDead_inflow_i(t + dt)
```

- **Why this term exists:** Even if macrophages are completely wiped out (`Mac_i = 0`), dead debris still breaks down slowly via passive enzymatic autolysis and drainage (`k_auto_i`).
- **Why this math form:** Adding independent parallel clearance pathways (`k_auto_i + k_phag_i`) inside `exp(-k_clear_i * dt)` guarantees `VolDead_i(t + dt) >= 0` strictly for any `dt`, while adding `VolDead_inflow_i(t + dt)` appends the newly dead carcasses created at the end of the current step's Markov draw.
- **Edge case:** In an avascular hypoxic core (`k_auto_i ~ 0`, `s_Mac_i ~ 0`), `k_clear_i -> 0` and `VolDead_i` accumulates into a persistent necrotic core that continues occupying physical space (`phi_solid_i`) and generating solid pressure (`P_solid_i`).

**How the parts interact:** Parts A, B, and C couple systemic organ toxicity (`W_marrow`), local drug levels (`d_Mac_chemo`), and spatial mechanics (`VolDead_i` inside `phi_solid_i`): heavy chemo kills tumor cells and fills `VolDead_i`, but simultaneously suppresses marrow and macrophages — delaying debris clearance and tumor shrinkage on MRI until after the treatment cycle eases. Meanwhile, surviving `Mac_i` also feed MMP secretion (Eq. 11.3), antigen presentation (`Ag_tot`, Step 18), and CRS IL-6 amplification (Step 16).

**Symbol Intuition Table (Shared Across Equation 11.6)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `s_Mac_i` | A | Baseline macrophage vascular influx per unit grid volume | High in well-perfused `Set_Nc`, low/near `0` in hypoxic `Set_Np`; `0` blocks new blood macrophages |
| `W_marrow(t) / W_marrow0` | A | Normalized bone-marrow output from Friberg model (Step 15a) | Drops during myelosuppression, directly slowing macrophage replenishment in the tumor |
| `eta_Mac`, `phi_rec_Mac`, `eta_Mac_lys` | A | Debris and lysis recruitment boosts and half-max debris fraction | Larger `eta_Mac` / `eta_Mac_lys` pull more cleanup macrophages in after tumor death; `0` leaves influx flat |
| `d_Mac0`, `d_Mac_chemo` | A | Natural macrophage turnover and local chemo kill rate | Higher chemo kill depletes local `Mac_i`, slowing phagocytosis and weakening antigen presentation |
| `c_phag`, `phi_m50` | B | Max debris volume eaten per macrophage per time, and half-sat debris fraction | Higher `c_phag` clears dead cores faster; smaller `phi_m50` means macrophages hit max eating speed at lower debris loads |
| `k_auto_i` | C | Passive non-macrophage autolysis and drainage rate | Provides slow baseline debris clearance even when `Mac_i = 0`; low in poorly perfused cores |

---

### Intuition for Step 12: Mechanical Crowding, Solid Pressure, and Cell Migration

*[<- Back to Step 12 Equations](#step-12-mechanical-crowding-solid-pressure-and-cell-migration)*

---

#### Equation 12.1: Solid Packing Fraction and Mechanical Contact Inhibition (`phi_solid_i`, `phi_crowd_i`, `phi_crowd_imm_i`)

**Master equations:**

```text
phi_solid_i(t)     = ( VolCell_i(t) + VolECM_i(t) + VolDead_i(t) + VolOther_i(t) ) / V_geom_i
                   = ( V_phys_i(t) - VolFluid_i(t) ) / V_geom_i

phi_crowd_i(s, t)  = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd(s) )
phi_crowd_imm_i(t) = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd_imm )
```

**High-level structure:** Measure how much of fixed box `i` is physically filled by non-water solid components (Part A), then convert that packing fraction into a smooth `[0, 1]` mechanical brake that shuts down cell division before the box overflows (Part B).

##### Part A — Local Solid Volume Fraction (`phi_solid_i`)

```text
phi_solid_i(t) = ( VolCell_i(t) + VolECM_i(t) + VolDead_i(t) + VolOther_i(t) ) / V_geom_i
               = ( V_phys_i(t) - VolFluid_i(t) ) / V_geom_i
```

- **Why this term exists:** Cells do not compete for space only with other live cancer cells — dense collagen fibers (`VolECM_i`), uncleared dead carcasses (`VolDead_i`), immune cells (inside `VolCell_i`), and blood-vessel lumens (`VolOther_i`) all occupy physical room. Free interstitial water (`VolFluid_i`) can be displaced out of the box, so it is excluded from solid crowding.
- **Why this math form:** Dividing by fixed geometric box volume `V_geom_i` makes `phi_solid_i` dimensionless and **octree scale-invariant**: splitting 1 box into 8 divides both solid volumes and `V_geom_i` by 8, leaving crowding completely unchanged. Bounding the ceiling by `phi_max_i <= 1 - VolFluid_min_i / V_geom_i` guarantees that solid packing always leaves room for the minimum hydration floor from Step 11.
- **Edge case:** Because fixed Eulerian boxes can temporarily be overstuffed before pressure pushes cells out, `phi_solid_i(t)` can momentarily exceed `phi_max_i` (which is why Part B needs `max(0, ...)`).

##### Part B — State-Specific Contact Inhibition Factor (`phi_crowd_i`, `phi_crowd_imm_i`)

```text
phi_crowd_i(s, t)  = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd(s) )
phi_crowd_imm_i(t) = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd_imm )
```

- **Why this term exists:** Oxygen and glucose (Step 9) capture *metabolic* crowding (starvation), but even in a well-perfused box (`Set_Nc`) with unlimited oxygen and nutrients, cells must stop dividing when physically pressed on all sides (contact inhibition).
- **Why this math form:** Raising `phi_solid_i / phi_max_i` to exponent `m_crowd(s) > 0` generalizes classic logistic crowding (`m_crowd = 1`).
  - *Cancer vs. healthy control:* Healthy resident cells (`Set_healthy`) take a smaller `m_crowd(s)` (or tighter ceiling `phi_max_healthy`), keeping normal tissue quietly parked in `G0` unless neighboring tissue is injured or cleared. Cancer clones take a larger `m_crowd(s) > 1`, meaning they ignore crowding until packing gets very close to `phi_max_i` — directly capturing cancer's hallmark loss of contact inhibition.
  - *`max(0, ...)` clamp:* Prevents division hazards (Step 7c) or immune proliferation (`Prolif_T_i`, `Prolif_CAR_i` in Steps 18–19) from ever turning negative if a box is temporarily overstuffed (`phi_solid_i > phi_max_i`).
- **Edge case:** In an empty box (`phi_solid_i = 0`), `phi_crowd_i = 1` (zero mechanical brake); at or above maximum packing (`phi_solid_i >= phi_max_i`), `phi_crowd_i = 0` (division and `G0 -> G1 -> S` entry halt completely).

**How the parts interact:** `phi_solid_i` links Step 11's five-phase volume bookkeeping straight back into Step 7's Markov clock and Steps 18–19's immune expansion. Because dead debris (`VolDead_i`) sits inside `phi_solid_i`, a dense uncleared necrotic core physically suppresses regrowth until macrophages clear the debris and free up space.

**Symbol Intuition Table (Shared Across Equation 12.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `phi_solid_i(t)` | A, B | Fraction of box `i` occupied by non-fluid solid matter | Rising toward `phi_max_i` drives `phi_crowd_i -> 0` and raises solid pressure (Eq. 12.2) |
| `phi_max_i` | B | Maximum physical solid packing fraction (typically `0.80-0.85`) | Higher ceiling lets more cells/ECM pack into a box before division shuts down |
| `m_crowd(s)`, `m_crowd_imm` | B | Sharpness of contact inhibition for cell state `s` and local immune pools | Larger `m_crowd` keeps `phi_crowd_i` near `1` until the box is almost full (aggressive cancer); `m_crowd = 1` is linear logistic slowdown |
| `phi_crowd_i(s, t)` | B | Dimensionless division/cycle-entry throttle fed into Step 7c | `1` = free division; `0` = complete mechanical arrest in `G0`/before mitosis |

---

#### Equation 12.2: Local Solid Mechanical Pressure (`P_solid_i`)

```text
P_solid_i(t) = K_solid * max( 0, phi_solid_i(t) - phi_0 )^gamma_p
```

**Core idea:** Once solid tissue inside a box is packed tighter than its relaxed resting density (`phi_0`), compressed cells and collagen push back elastically, generating solid mechanical pressure that drives outward tumor expansion.

**Why it is shaped this way:**
- **`max(0, phi_solid_i - phi_0)`:** Below the stress-free packing threshold `phi_0`, cells are not squeezed against each other, so solid compression stress is strictly `0` (no fake negative tension pulling cells apart).
- **Power law `^gamma_p` (`gamma_p >= 1`):** Biological tissues stiffen nonlinearly as they compress — a little extra packing above `phi_0` creates gentle pressure, whereas approaching full packing (`phi_solid_i -> phi_max_i`) causes pressure to spike steeply and strongly shove excess cells into neighboring boxes.
- **Resting pressure trick (`phi_0` slightly below normal healthy packing):** Setting `phi_0` just below normal healthy tissue density gives surrounding healthy margin boxes a small baseline resting pressure (`P_solid > 0`). When therapy kills tumor cells and clears debris inside the tumor (`phi_solid_i` drops below `phi_0`), `P_solid_tumor` falls below `P_solid_healthy` — so healthy surrounding tissue naturally relaxes inward to close the space instead of leaving a permanent hollow gap.
- **Separate from `P_fluid_i` (Step 13):** `P_solid_i` tracks solid-on-solid squeezing (pushing cells via `r_push_ij,s`), whereas `P_fluid_i` tracks total-volume hydrostatic pressure (driving interstitial water via Darcy flow). Both `VolECM_i` and `VolDead_i` contribute to `P_solid_i` while remaining anchored/stationary inside their boxes.

**Extreme-case checks:**
- *When `phi_solid_i <= phi_0` (sparse or cleared cavity):* `P_solid_i = 0` — box cannot push cells out, and becomes a sink that higher-pressure neighbors push cells into.
- *When `K_solid` is very large:* Tissue behaves almost incompressibly; even tiny overpacking above `phi_0` generates strong outward pushing (also tightening the explicit CFL timestep bound in Step 13).

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `K_solid` | Effective solid tissue elastic stiffness | Higher stiffness generates stronger pushing pressure for the same amount of overpacking; `0` disables solid pressure |
| `phi_0` | Stress-free solid packing threshold (`0 <= phi_0 < phi_max_i`) | Lower `phi_0` turns on resting solid pressure earlier; setting it slightly below normal tissue packing enables healthy tissue inward relaxation |
| `gamma_p` | Nonlinear stiffening exponent (`>= 1`) | `1` is linear Hookean pressure; `> 1` makes pressure gentle near `phi_0` and very stiff when tightly jammed |
| `P_solid_i(t)` | Local solid compressive pressure inside box `i` | Differences `P_solid_i - P_solid_j` directly drive bulk mechanical cell advection (Eq. 12.3) |

---

#### Equation 12.3: Inter-Grid Cell Transport Rate — Active Crawling vs. Mechanical Pushing (`r_mig_ij,s`)

**Master equations:**

```text
r_mig_ij,s(t)   = r_crawl_ij,s(t) + r_push_ij,s(t)

r_crawl_ij,s(t) = ( D_mot_s * Area_ij / ( V_geom_i * d_ij ) ) * Suit_ij,s(t)
Suit_ij,s(t)    = max( 0, 1 - ( phi_solid_j(t) / phi_max_j )^m_mig )
                * exp( -c_ecm_mig_s * phi_ecm_ij(t) )
                * exp( Sum over q in Set_sub of [ chi_mig_s,q * ( h_q(t, j) - h_q(t, i) ) ] )

r_push_ij,s(t)  = ( mu_adv_s * Area_ij / ( V_geom_i * d_ij ) ) * max( 0, P_solid_i(t) - P_solid_j(t) )
```

*(with face-average ECM density `phi_ecm_ij(t) = 0.5 * ( VolECM_i(t) / V_geom_i + VolECM_j(t) / V_geom_j )`, and optional ECM pushing hindrance `exp( -c_ecm_adv * phi_ecm_ij(t) )` scaling `mu_adv_s`)*

**High-level structure:** `Total per-cell exit rate from box i to neighbor j = (Part A: Active self-propelled crawling guided by space, ECM, and chemicals) + (Part B: Passive one-way bulk pushing down a solid-pressure gradient)`. Both parts share exact finite-volume geometry scaling (`Area_ij / (V_geom_i * d_ij)`) so transport speed has exact units of `1 / time` across any octree box size.

##### Part A — Active Crawling and Neighbor Suitability (`r_crawl_ij,s`, `Suit_ij,s`)

```text
r_crawl_ij,s(t) = ( D_mot_s * Area_ij / ( V_geom_i * d_ij ) ) * Suit_ij,s(t)
Suit_ij,s(t)    = max( 0, 1 - ( phi_solid_j(t) / phi_max_j )^m_mig )
                * exp( -c_ecm_mig_s * phi_ecm_ij(t) )
                * exp( Sum over q in Set_sub of [ chi_mig_s,q * ( h_q(t, j) - h_q(t, i) ) ] )
```

- **Why this term exists:** Invasive cancer clones actively crawl into surrounding healthy margin boxes even without high pressure, seeking oxygen/nutrients or fleeing toxic/acidic cores — while physical space limits and dense collagen walls slow them down.
- **Why this math form:**
  - *Geometry factor `D_mot_s * Area_ij / (V_geom_i * d_ij)`:* Matches the exact 3D finite-volume diffusion discretization (`(length^2 / time) * area / (volume * length) = 1 / time`). A cell leaves faster through a larger shared face (`Area_ij`) or out of a smaller box (`V_geom_i`), and slower when box centers are farther apart (`d_ij`).
  - *Destination space factor `max(0, 1 - (phi_solid_j / phi_max_j)^m_mig)`:* Stops cells from actively crawling into a neighbor box `j` that is already packed full.
  - *ECM physical barrier `exp(-c_ecm_mig_s * phi_ecm_ij)`:* Dense collagen across the face acts as a porous mesh that slows crawling exponentially while staying strictly positive. When invasive clones secrete MMP (Step 11.3), `phi_ecm_ij` drops and `exp(-c_ecm_mig_s * phi_ecm_ij)` rises — directly linking matrix digestion to faster invasion.
  - *Chemotaxis bias `exp(Sum chi_mig_s,q * (h_q(j) - h_q(i)))`:* Uses bounded Hill differences `(h_q(j) - h_q(i)) in [-1, 1]` inside `exp(...)` so crawling stays strictly positive in all directions while biasing movement toward higher oxygen/nutrients (`chi > 0`) or away from high acid/toxins (`chi < 0`).
- **Edge case:** For immobile cell states (`D_mot_s = 0`), active crawling shuts off (`r_crawl_ij,s = 0`), yet those cells can still be physically shoved outward by Part B when pressure builds.

##### Part B — Mechanical Solid-Pressure Pushing / Advection (`r_push_ij,s`)

```text
r_push_ij,s(t) = ( mu_adv_s * Area_ij / ( V_geom_i * d_ij ) ) * max( 0, P_solid_i(t) - P_solid_j(t) )
```

- **Why this term exists:** Solid tumors expand mostly because dividing cells physically shove neighbors outward (Darcy bulk advection), not just because individual cells crawl. Without `r_push_ij,s`, rapidly dividing non-motile cells in a well-perfused rim would stay trapped in their home box forever.
- **Why this math form:**
  - *Darcy bulk flow geometry:* Pressure gradient across the face is `(P_solid_i - P_solid_j) / d_ij`, multiplied by mechanical mobility `mu_adv_s` and face-to-volume ratio `Area_ij / V_geom_i` — giving exact units of `1 / time` consistent with finite-volume continuum mixture mechanics.
  - *Strictly one-way `max(0, P_solid_i - P_solid_j)`:* Mechanical pushing only moves cells **down** a pressure hill (from higher pressure `i` to lower pressure `j`), never uphill.
  - *Optional `exp(-c_ecm_adv * phi_ecm_ij)`:* Lets stiff fibrotic stroma resist bulk pushing in addition to active crawling.
- **Edge case:** When box `i` and neighbor `j` sit at equal pressure (`P_solid_i = P_solid_j`), pushing stops identically (`r_push_ij,s = 0`).

**How the parts interact:** Adding `r_crawl_ij,s + r_push_ij,s` lets two distinct clinical invasion behaviors emerge naturally from one equation: a cohesive non-invasive tumor (`D_mot_s ~ 0`, `mu_adv_s > 0`) expands smoothly outward like an inflating sphere driven by internal division pressure, whereas an invasive MMP-secreting clone (`D_mot_s > 0`, high `p_mmp_s`) digests ECM ahead of the rim and actively infiltrates healthy margin boxes even at low pressure.

**Symbol Intuition Table (Shared Across Equation 12.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Area_ij / (V_geom_i * d_ij)` | A, B | Finite-volume geometric transport factor (`1 / length^2`) | Scales up by `4x` every time a box splits 1-to-8 (`d_ij` halves), keeping macroscopic travel speed invariant across octree levels |
| `D_mot_s` | A | Intrinsic active crawling diffusivity of cell state `s` | Higher values make state `s` invade faster; `0` means non-crawling cells (move only when pushed) |
| `m_mig` | A | Sensitivity of crawling cells to crowding in destination box `j` | Higher `m_mig` lets cells keep crawling into nearly full neighbors; stops at `phi_solid_j >= phi_max_j` |
| `c_ecm_mig_s`, `c_ecm_adv` | A, B | Physical collagen/ECM resistance against crawling and bulk pushing | Higher values trap cells behind dense stroma until MMP degrades `phi_ecm_ij`; `0` ignores matrix hindrance |
| `chi_mig_s,q` | A | Chemotactic bias toward (`> 0`) or away from (`< 0`) substance `q` | Larger magnitude steers crawling strongly along chemical gradients; `0` gives undirected random motility |
| `mu_adv_s` | B | Mechanical Darcy mobility under solid pressure differences | Higher values relieve overpacking faster by pushing cells out; `0` anchors cells in place |

---

#### Equation 12.4: Competing-Risks Migration Probabilities and Stochastic Flux Draws (`p_mig_i,s`, `p_mig_ij,s`, `F_mig_i_to_j,s`)

**Master equations:**

```text
Continuous-time competing-risks form (with R_mig_i,s(u) = Sum over j in Nbr_i(t) of r_mig_ij,s(u)):
  tau_mig_i,s(t) = Integral from u = t to t + dt of R_mig_i,s(u) du
  p_mig_i,s(t)   = 1 - exp( -tau_mig_i,s(t) )
  p_mig_ij,s(t)  = [ Integral from u = t to t + dt of ( r_mig_ij,s(u) * exp( -Integral from v = t to u of R_mig_i,s(v) dv ) ) du ]
                   / p_mig_i,s(t)

Quasi-static closed form (holding r_mig_ij,s(t) constant over small dt):
  p_mig_i,s(t)   = 1 - exp( -R_mig_i,s(t) * dt )
  p_mig_ij,s(t)  = r_mig_ij,s(t) / R_mig_i,s(t)        (guarded: if R_mig_i,s = 0, set p_mig_i,s = 0 and F_mig_out = 0)

Stochastic integer transport draws:
  F_mig_out_i,s(t) ~ Binomial( N_i,s_local(t + dt), p_mig_i,s(t) )
  ( F_mig_i_to_j,s(t) : j in Nbr_i(t) ) ~ Multinomial( F_mig_out_i,s(t), ( p_mig_ij,s(t) : j in Nbr_i(t) ) )
```

**High-level structure:** Use the exact same continuous-time competing-risks clock from Step 7 to turn neighbor exit rates into bounded exit probabilities (Part A), then draw exact integer migrating cell counts in two fast stages so rare clones keep full stochasticity without ever sending out negative or fractional cells (Part B).

##### Part A — Competing-Risks Exit Probability and Neighbor Choice (`p_mig_i,s`, `p_mig_ij,s`)

```text
p_mig_i,s(t)  = 1 - exp( -R_mig_i,s(t) * dt )
p_mig_ij,s(t) = r_mig_ij,s(t) / R_mig_i,s(t)
```

- **Why this term exists:** A naive linear approximation (`p_mig_ij = r_mig_ij * dt`) can easily sum above `1` when a box splits finely (`Area_ij / (V_geom_i * d_ij)` jumps 4x) or pressure spikes, trying to move more than `100%` of the cells out of box `i`.
- **Why this math form:** Treating every neighbor face `j in Nbr_i(t)` as a competing Poisson alarm clock with total exit speed `R_mig_i,s = Sum_j r_mig_ij,s` guarantees `p_mig_i,s = 1 - exp(-R_mig_i,s * dt)` stays strictly inside `[0, 1)` for any rate and any `dt`, while `p_mig_ij,s` automatically sums to `1` across all neighbors `j`. Under small `dt` (where `r_mig_ij,s` is held constant across the transport step), the competing-risks integral collapses identically to the simple ratio `r_mig_ij,s / R_mig_i,s`.
- **Edge case:** Whenever `R_mig_i,s = 0` (for example, an immobile state in a low-pressure box), the explicit zero-rate guard sets `p_mig_i,s = 0` and `F_mig_out_i,s = 0`, cleanly avoiding `0 / 0` inside `p_mig_ij,s`.

##### Part B — Two-Stage Binomial / Multinomial Integer Transport (`F_mig_out_i,s`, `F_mig_i_to_j,s`)

```text
F_mig_out_i,s(t) ~ Binomial( N_i,s_local(t + dt), p_mig_i,s(t) )
( F_mig_i_to_j,s(t) : j in Nbr_i(t) ) ~ Multinomial( F_mig_out_i,s(t), ( p_mig_ij,s(t) : j in Nbr_i(t) ) )
```

- **Why this term exists:** Deterministic continuum migration produces tiny fractional leaks (like `0.003` resistant cancer cells entering a healthy margin box), which artificially seeds new tumor fronts everywhere. Stochastic integer draws preserve realistic discrete invasion thresholds when clone counts are small.
- **Why this math form:** First drawing how many cells leave box `i` (`F_mig_out_i,s <= N_i,s_local`) via Binomial, then partitioning those exact `F_mig_out_i,s` leavers across faces via Multinomial, guarantees:
  1. Box `i` can **never** go negative (`F_mig_out_i,s <= N_i,s_local` strictly).
  2. Every single cell leaving `i` lands in exactly one neighbor `j` (`Sum_j F_mig_i_to_j,s = F_mig_out_i,s`, exact integer conservation).
  3. Millions of identical cells move in two constant-time draws, matching Step 8's scalability.
- **Edge case:** When `N_i,s_local` is huge (millions of cells), the Binomial/Multinomial draws concentrate tightly around their deterministic finite-volume PDE mean; when `N_i,s_local = 1` (a lone resistant survivor), that cell either stays or hops wholly into one neighbor box.

**How the parts interact:** Parts A and B keep spatial cell transport mathematically parallel to Step 7 and Step 8's local Markov layer — exact competing-risks probabilities feeding fast Binomial/Multinomial draws — while obeying Step 13's CFL sub-step bound (`dt_sub`) so high-pressure boxes never overshoot into checkerboard oscillations.

**Symbol Intuition Table (Shared Across Equation 12.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `R_mig_i,s(t)` | A | Summed out-migration rate of state `s` across all faces of box `i` | Higher total rate raises `p_mig_i,s` toward `1`; if `0`, zero-rate guard sets `F_mig_out = 0` |
| `p_mig_i,s(t)` | A, B | Probability that one cell of state `s` leaves box `i` during `[t, t + dt]` | Always bounded in `[0, 1)`; approaches `R_mig_i,s * dt` for small `dt` |
| `p_mig_ij,s(t)` | A, B | Conditional probability that a leaving cell picks specifically neighbor `j` | Always sums to `1` over `j in Nbr_i(t)`; weights steeper pressure drops and better chemotaxis higher |
| `F_mig_out_i,s`, `F_mig_i_to_j,s` | B | Exact integer counts of state `s` cells leaving `i` and crossing face `(i, j)` | Strictly non-negative integers conserving total cell count across the entire 3D grid |

---

#### Equation 12.5: Post-Migration Cell Count and Volume-Conserving Cell Size Update (`N_i,s`, `cellSize_i,s_final`)

```text
N_i,s_stay(t + dt) = N_i,s_local(t + dt) - F_mig_out_i,s(t)
N_i,s(t + dt)      = N_i,s_stay(t + dt) + Sum over j in Nbr_i(t) of F_mig_j_to_i,s(t)

If N_i,s(t + dt) > 0:
  cellSize_i,s_final(t + dt) = [ N_i,s_stay(t + dt) * cellSize_i,s(t + dt)
                                 + Sum over j in Nbr_i(t) of ( F_mig_j_to_i,s(t) * cellSize_j,s(t + dt) ) ]
                               / N_i,s(t + dt)
Else:
  cellSize_i,s_final(t + dt) = cellSize_i,s(t + dt)
```

**Core idea:** When cells migrate from neighbor `j` into box `i`, they physically carry their own individual cell volume `cellSize_j,s` with them, so box `i`'s updated average cell size must be a count-weighted mix of staying cells and incoming immigrants.

**Why it is shaped this way:**
- **Exact conservation of total cellular volume across faces:** Because local drug and osmotic concentrations vary from box to box (Step 11.2), cells of the same state `s` can be swollen in box `j` (`cellSize_j,s` large) and normal-sized in box `i` (`cellSize_i,s` smaller). If we simply multiplied the new count `N_i,s(t + dt)` by box `i`'s old `cellSize_i,s`, crossing a face would silently create or destroy physical volume without transferring water.
- **Exact telescoping sum:** Multiplying `cellSize_i,s_final` by `N_i,s(t + dt)` gives `N_i,s_stay * cellSize_i,s + Sum_j (F_mig_j_to_i,s * cellSize_j,s)`. Summing across all boxes `i` cancels every migrating cell's outgoing volume against its incoming volume identically — total `Sum_i VolCell_i` before and after migration is conserved to machine precision.
- **`Else` branch for empty states (`N_i,s(t + dt) = 0`):** Prevents `0 / 0` when all cells of state `s` leave a box, keeping a valid positive reference `cellSize_i,s` ready in case state `s` re-enters later.

**Extreme-case checks:**
- *When no cells enter from neighbors (`F_mig_j_to_i,s = 0` for all `j`):* `N_i,s = N_i,s_stay`, so `cellSize_i,s_final = cellSize_i,s` unchanged.
- *When cancer cells invade a previously empty healthy margin box (`N_i,s_stay = 0`, all `N_i,s` came from tumor rim box `j`):* The margin box automatically inherits the exact incoming volume `cellSize_j,s` of the invading cells, which then gradually adapts to the margin box's chemistry in the next step via Step 11.2.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `N_i,s_stay(t + dt)` | Cells of state `s` that remained inside box `i` during migration | Anchors `cellSize_i,s_final` toward box `i`'s pre-migration cell size |
| `F_mig_j_to_i,s(t)` | Incoming cells of state `s` arriving across face from neighbor `j` | Pulls `cellSize_i,s_final` toward neighbor `j`'s cell volume `cellSize_j,s` in exact proportion to immigrant share |
| `cellSize_i,s_final(t + dt)` | Post-migration volume-conserving average cell size of state `s` in box `i` | Guarantees `Sum_i VolCell_i` is strictly unchanged by spatial cell transport |

---

### Intuition for Step 13: Interstitial Fluid Pressure, Fluid Exchange, and Flux Limiter

*[<- Back to Step 13 Equations](#step-13-interstitial-fluid-pressure-fluid-exchange-and-flux-limiter)*

---

#### Equation 13.1: Local Interstitial Fluid Pressure (`P_fluid_i`)

```text
P_fluid_i(t) = P_0 + K_fluid * ( ( V_phys_i(t) / V_geom_i ) - 1 )
```

**Core idea:** On a fixed 3D Eulerian box that cannot stretch or shrink, stuffing more total physical volume (`V_phys_i`) into the box than its geometric size (`V_geom_i`) raises interstitial fluid pressure linearly above baseline `P_0`; clearing tissue out drops fluid pressure below `P_0`, creating gentle suction that pulls water back in so empty vacuum pockets never form.

**Why it is shaped this way:**
- **Dimensionless volume mismatch `(V_phys_i / V_geom_i) - 1`:** Using the ratio `V_phys_i / V_geom_i` makes fluid pressure completely **octree scale-invariant** — splitting 1 box into 8 divides both `V_phys_i` and `V_geom_i` by 8, leaving `P_fluid_i` unchanged. Subtracting `1` centers the mismatch at `0` when the box is exactly full (`V_phys_i = V_geom_i`).
- **Why total `V_phys_i` (unlike `P_solid_i` in Step 12):** Solid pressure `P_solid_i` tracks only solid-on-solid squeezing (`phi_solid_i`) and is clamped at `0`. Interstitial fluid pressure `P_fluid_i` responds to the **entire** tissue volume inside the box (cells + ECM + debris + fluid + other) and is deliberately allowed to dip *below* `P_0` when `V_phys_i < V_geom_i` — that pressure drop below `P_0` is what draws fluid in from blood vessels and neighbors after tumor cells die and clear out.
- **Linear bulk stiffness `K_fluid`:** Tissue fluid is nearly incompressible, so even a small fractional overfill (`V_phys_i / V_geom_i > 1`) multiplied by a stiff `K_fluid` produces a strong pressure spike that rapidly vents excess water across capillaries, lymphatics, and neighbor faces.

**Extreme-case checks:**
- *When `V_phys_i = V_geom_i` (normal balanced tissue):* `P_fluid_i = P_0` (baseline homeostatic interstitial pressure).
- *When `V_phys_i > V_geom_i` (growing tumor, immune infiltration, or needle fluid injection):* `P_fluid_i > P_0`, driving water outward and raising the CAR-T vascular entry barrier (`f_bar_i` in Step 19c).
- *When `V_phys_i < V_geom_i` (rapid debris clearance after chemo/ablation):* `P_fluid_i < P_0`, creating a local pressure sink that pulls fluid inward from capillaries and surrounding tissue until `V_phys_i` returns near `V_geom_i`.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `V_phys_i(t) / V_geom_i` | Fractional physical fill ratio of fixed box `i` | `> 1` means overstuffed (high pressure pushing water out); `< 1` means underfilled (low pressure drawing water in) |
| `P_0` | Baseline homeostatic interstitial fluid pressure when `V_phys_i = V_geom_i` | Sets the neutral reference pressure (also the zero-barrier baseline for CAR-T entry in Step 19c) |
| `K_fluid` | Effective bulk fluid stiffness (incompressibility penalty) | Higher `K_fluid` enforces `V_phys_i ~ V_geom_i` more tightly and drives faster water venting (tightening Eq. 13.4's CFL bound) |
| `P_fluid_i(t)` | Local interstitial fluid pressure inside box `i` | Drives capillary filtration, lymphatic drainage, Darcy flow (Eq. 13.2), and convective drug washout (Step 9) |

---

#### Equation 13.2: Raw Physical Fluid Fluxes — Starling, Lymphatic, and Darcy Laws (`Q_vasc_i`, `Q_lymph_i`, `Q_raw_i_to_j`)

**Master equations:**

```text
Q_vasc_i(t)    = L_vasc_i * V_geom_i * ( P_cap_eff - P_fluid_i(t) )
Q_lymph_i(t)   = L_lymph_i * V_geom_i * max( 0, P_fluid_i(t) - P_lymph )

kappa_fl_i(t)  = kappa_fl_0 * exp( -c_perm * phi_solid_i(t) )
kappa_fl_ij(t) = ( 2 * kappa_fl_i(t) * kappa_fl_j(t) ) / ( kappa_fl_i(t) + kappa_fl_j(t) )

Q_raw_i_to_j   = kappa_fl_ij(t) * ( Area_ij / d_ij ) * max( 0, P_fluid_i(t) - P_fluid_j(t) )   for j in Nbr_i(t)
```

**High-level structure:** Implement the classical **Baxter–Jain** continuum physics of tumor fluid transport on a 3D adaptive grid: water leaks in or out across capillary walls (Part A), drains out through one-way lymphatic valves (Part B), and percolates through porous tissue spaces from high-pressure to low-pressure neighbor boxes (Part C).

##### Part A — Transvascular Capillary Filtration (Starling's Law, `Q_vasc_i`)

```text
Q_vasc_i(t) = L_vasc_i * V_geom_i * ( P_cap_eff - P_fluid_i(t) )
```

- **Why this term exists:** Blood capillaries are leaky pipes — fluid filters out of vessels into tissue when blood pressure exceeds tissue pressure, and reabsorbs back into vessels if tissue pressure ever climbs higher than `P_cap_eff`.
- **Why this math form:**
  - *`L_vasc_i * V_geom_i`:* Vascular wall surface area inside a box scales with box volume `V_geom_i`. Parameterizing `L_vasc_i` per unit volume keeps vascular leakage strictly **octree invariant** under 1-to-8 splits and 8-to-1 merges.
  - *Signed driving force `P_cap_eff - P_fluid_i(t)`:* Unlike lymphatics, capillaries allow two-way exchange (`P_cap_eff` already lumps hydrostatic capillary pressure minus osmotic oncotic pull). When tumor fluid pressure rises up to `P_cap_eff`, vascular inflow stalls automatically.
- **Edge case:** In avascular necrotic or ablated cores (`L_vasc_i = 0`), capillary fluid exchange shuts off completely (`Q_vasc_i = 0`).

##### Part B — One-Way Lymphatic Drainage (`Q_lymph_i`)

```text
Q_lymph_i(t) = L_lymph_i * V_geom_i * max( 0, P_fluid_i(t) - P_lymph )
```

- **Why this term exists:** In healthy tissue, lymphatic capillaries act as overflow drains that prevent fluid buildup and keep `P_fluid` low. Inside solid tumor cores, growing cancer cells crush lymphatic vessels (`L_lymph_i ~ 0`), trapping fluid inside the mass.
- **Why this math form:** Wrapping `P_fluid_i - P_lymph` inside `max(0, ...)` enforces **physical one-way lymphatic valves** — lymphatics can drain excess fluid out when `P_fluid_i > P_lymph`, but they never pump lymph backward into tissue when `P_fluid_i < P_lymph`. Scaling by `V_geom_i` preserves exact octree invariance.
- **Edge case:** Inside a tumor core where lymphatics are absent (`L_lymph_i = 0`), `Q_lymph_i = 0`; in surrounding healthy margin boxes (`L_lymph_i > 0`), lymphatics actively drain the fluid pushed out from the tumor rim.

##### Part C — Packing-Dependent Permeability and Harmonic-Mean Darcy Flow (`kappa_fl_i`, `kappa_fl_ij`, `Q_raw_i_to_j`)

```text
kappa_fl_i(t)  = kappa_fl_0 * exp( -c_perm * phi_solid_i(t) )
kappa_fl_ij(t) = ( 2 * kappa_fl_i(t) * kappa_fl_j(t) ) / ( kappa_fl_i(t) + kappa_fl_j(t) )
Q_raw_i_to_j   = kappa_fl_ij(t) * ( Area_ij / d_ij ) * max( 0, P_fluid_i(t) - P_fluid_j(t) )
```

- **Why this term exists:** Interstitial water flows through the microscopic porous gaps between cells and collagen fibers from higher-pressure boxes into lower-pressure neighbors (Darcy's law).
- **Why this math form:**
  - *`kappa_fl_0 * exp(-c_perm * phi_solid_i)`:* Tightly packed cells and dense ECM squeeze the pores shut, dropping hydraulic permeability exponentially while staying strictly positive (`> 0`).
  - *Harmonic mean `kappa_fl_ij`:* Water crossing face `(i, j)` travels through half of box `i` and half of box `j` in series — just like diffusivity in Step 9.1, resistances in series combine via the harmonic mean, which guarantees exact face symmetry (`kappa_fl_ij = kappa_fl_ji`) and ensures a dense impermeable wall (`kappa_fl_j -> 0`) actually blocks flow (`kappa_fl_ij -> 0`).
  - *Directed outflow `max(0, P_fluid_i - P_fluid_j)`:* Splits bidirectional Darcy flow cleanly into one-way non-negative outflows (`Q_raw_i_to_j >= 0` leaving `i`, and `Q_raw_j_to_i >= 0` entering `i` from `j`) so Equation 13.3's outflow limiter and Step 9.2's upwind drug convection plug in directly.
- **Edge case:** When two neighbors sit at equal fluid pressure (`P_fluid_i = P_fluid_j`), `Q_raw_i_to_j = Q_raw_j_to_i = 0`.

**How the parts interact:** Parts A, B, and C reproduce the famous **Baxter–Jain tumor pressure profile** automatically: inside the tumor, leaky capillaries (`L_vasc_i > 0`) push water in while crushed lymphatics (`L_lymph_i ~ 0`) fail to drain it, so `P_fluid_i` climbs to a high flat plateau near `P_cap_eff`. At the tumor rim bordering healthy margin boxes (which have working lymphatics and low `P_fluid`), `P_fluid` drops steeply — driving strong outward Darcy flow (`Q_raw_i_to_j`) that flushes drugs outward (Step 9.2) and pushes CAR-T cells away (Step 19c).

**Symbol Intuition Table (Shared Across Equation 13.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `L_vasc_i`, `P_cap_eff` | A | Capillary hydraulic leakiness per volume and effective driving capillary pressure | Higher `L_vasc_i` speeds fluid exchange with blood; `P_cap_eff` sets the ceiling that tumor IFP climbs toward; `0` means avascular |
| `L_lymph_i`, `P_lymph` | B | Lymphatic drainage capacity per volume and one-way valve pressure threshold | Positive in healthy margin (keeps `P_fluid` low); `0` inside tumor core traps fluid and elevates IFP |
| `kappa_fl_0`, `c_perm` | C | Baseline tissue hydraulic permeability and sensitivity to solid packing | Higher `kappa_fl_0` lets fluid vent faster across boxes; higher `c_perm` chokes off flow inside densely packed cores |
| `kappa_fl_ij(t)` | C | Symmetric harmonic-mean hydraulic permeability across shared face `(i, j)` | Dominated by whichever side of the face is denser/less permeable; guarantees flux symmetry |
| `Area_ij / d_ij` | C | Finite-volume face geometry factor (window area divided by center distance) | Scales Darcy volume flow cleanly across mixed coarse/fine octree neighbors |

---

#### Equation 13.3: Conservative Symmetric Outflow Limiter and Net Fluid Exchange (`beta_fl_i`, `netFluidEx_i`)

**Master equations:**

```text
Non-negative flux split & total raw outflow:
  Q_vasc_in_i   = max( 0,  Q_vasc_i(t) )
  Q_vasc_out_i  = max( 0, -Q_vasc_i(t) )
  Q_out_raw_i   = Q_vasc_out_i + Q_lymph_i(t) + Sum over j in Nbr_i(t) of Q_raw_i_to_j

Per-box outflow scaling factor beta_fl_i in [0, 1]:
  V_drain_max_i = max( 0, VolFluid_i(t) - VolFluid_min_i )
  beta_fl_i     = V_drain_max_i / ( Q_out_raw_i * dt )   if Q_out_raw_i * dt > V_drain_max_i
                = 1                                      otherwise

Symmetric limited fluxes and final net fluid exchange:
  Q_fl_i_to_j     = beta_fl_i * Q_raw_i_to_j       (used as outflow for i AND exact inflow for j)
  Q_vasc_eff_i    = Q_vasc_in_i - beta_fl_i * Q_vasc_out_i
  Q_lymph_eff_i   = beta_fl_i * Q_lymph_i(t)

  netFluidEx_i(t) = Q_vasc_eff_i - Q_lymph_eff_i
                  + Sum over j in Nbr_i(t) of ( Q_fl_j_to_i - Q_fl_i_to_j )
                  + Q_inj_i(t)
```

**High-level structure:** First check if box `i`'s combined raw outflows over step `dt` would drain more free water than actually exists above `VolFluid_min_i` (Part A); if so, scale down *every outgoing flux from box `i`* proportionally by `beta_fl_i` **before** handing those exact fluxes to neighbors as inflows, then add external injection water (Part B).

##### Part A — Non-Negative Outflow Budget and Scaling Factor (`Q_out_raw_i`, `V_drain_max_i`, `beta_fl_i`)

```text
Q_vasc_in_i   = max( 0,  Q_vasc_i(t) )
Q_vasc_out_i  = max( 0, -Q_vasc_i(t) )
Q_out_raw_i   = Q_vasc_out_i + Q_lymph_i(t) + Sum over j in Nbr_i(t) of Q_raw_i_to_j

V_drain_max_i = max( 0, VolFluid_i(t) - VolFluid_min_i )
beta_fl_i     = V_drain_max_i / ( Q_out_raw_i * dt )   if Q_out_raw_i * dt > V_drain_max_i   else 1
```

- **Why this term exists:** Because `P_fluid_i` depends on *total* volume `V_phys_i` (including dense cells and ECM), a heavily packed box can still have very high `P_fluid_i` even when its free interstitial water `VolFluid_i` is already down near `VolFluid_min_i`. Without an outflow limiter, high `P_fluid_i` would keep pushing water out and drive `VolFluid_i` below `VolFluid_min_i` (or even negative), even when Step 11.4 caps cell swelling at zero.
- **Why this math form:** Separating raw fluxes into strictly non-negative inflows and outflows isolates the exact worst-case water volume trying to leave box `i` during `[t, t + dt]` (`Q_out_raw_i * dt`). Dividing the safe drainable budget `V_drain_max_i` by `Q_out_raw_i * dt` produces a dimensionless throttle `beta_fl_i in [0, 1]` that trims all outgoing channels proportionally — and because the branch only runs when `Q_out_raw_i * dt > V_drain_max_i >= 0`, `Q_out_raw_i * dt > 0` strictly (zero division-by-zero risk).
- **Edge case:** In normal hydrated boxes where `VolFluid_i` has plenty of water above `VolFluid_min_i`, `beta_fl_i = 1` and the limiter stays completely inactive.

##### Part B — Symmetric Inter-Grid Conservation and External Injection Inflow (`Q_fl_i_to_j`, `netFluidEx_i`)

```text
Q_fl_i_to_j     = beta_fl_i * Q_raw_i_to_j
Q_vasc_eff_i    = Q_vasc_in_i - beta_fl_i * Q_vasc_out_i
Q_lymph_eff_i   = beta_fl_i * Q_lymph_i(t)

netFluidEx_i(t) = Q_vasc_eff_i - Q_lymph_eff_i
                + Sum over j in Nbr_i(t) of ( Q_fl_j_to_i - Q_fl_i_to_j )
                + Q_inj_i(t)
```

- **Why this term exists:** If you naively clamped `VolFluid_i(t + dt) = max(VolFluid_min_i, ...)` *after* updating fluid, neighbor `j` would still receive phantom water that box `i` never actually gave up — creating water out of thin air.
- **Why this math form:**
  - *Scale before summing inflows:* Defining `Q_fl_i_to_j = beta_fl_i * Q_raw_i_to_j` once per directed face and using that **exact same number** as box `i`'s outflow (`-Q_fl_i_to_j`) and neighbor `j`'s inflow (`+Q_fl_i_to_j`) guarantees that summing `(Q_fl_j_to_i - Q_fl_i_to_j)` across the whole 3D grid cancels identically to `0` (exact global water conservation).
  - *Inflows are never throttled:* `Q_vasc_in_i >= 0`, `Q_fl_j_to_i >= 0`, and external needle carrier fluid `Q_inj_i(t) >= 0` (from drug depots in Step 10 or CAR-T injections in Step 19) only *add* water to box `i`, so they can never push `VolFluid_i` below `VolFluid_min_i`.
- **Edge case:** Even in the worst case where every inflow is `0` (`Q_vasc_in_i = Q_fl_j_to_i = Q_inj_i = 0`) and `beta_fl_i < 1`, total water leaving box `i` equals `beta_fl_i * Q_out_raw_i * dt = V_drain_max_i` exactly, leaving `VolFluid_i(t) + netFluidEx_i(t) * dt = VolFluid_min_i` strictly.

**How the parts interact:** Parts A and B close the first half of the model's fluid positivity guarantee (`VolFluid_i(t) + netFluidEx_i(t) * dt >= VolFluid_min_i`), which hands a strictly non-negative water budget to Step 11.4's mitosis and swelling caps (`alpha_swell_i`) AND hands strictly non-negative, mass-conserving directed fluid streams (`Q_fl_i_to_j`, `Q_vasc_in_i`, `beta_fl_i * Q_vasc_out_i`, `Q_lymph_eff_i`) to Step 9.2's upwind convective solute transport.

**Symbol Intuition Table (Shared Across Equation 13.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Q_out_raw_i` | A | Sum of all raw outgoing water rates (vessels, lymphatics, Darcy faces) | If `Q_out_raw_i * dt > V_drain_max_i`, triggers `beta_fl_i < 1` to protect the hydration floor |
| `V_drain_max_i` | A | Free water currently available above `VolFluid_min_i` | Drops to `0` if box hits floor (`beta_fl_i = 0`, halting all fluid drainage until inflows refill box) |
| `beta_fl_i` | A, B | Symmetric outflow throttling factor in `[0, 1]` | `1` = unconstrained physical flow; `< 1` scales down all outgoing channels equally while keeping face flux conserved |
| `Q_fl_i_to_j` | B | Final conservative directed Darcy water flow from box `i` to neighbor `j` | Used identically as outflow for `i`, inflow for `j`, and convective solute carrier in Step 9.2 |
| `Q_inj_i(t)` | B | External needle carrier liquid volume rate (Step 10 drug or Step 19 CAR-T) | Adds water directly into box `i`, raising `P_fluid_i` on the next step to drive outward convective spread; `0` without local injection |
| `netFluidEx_i(t)` | B | Final conservative net interstitial fluid rate entering box `i` | Feeds directly into Step 11.4's `VolFluid_i(t + dt)` update |

---

#### Equation 13.4: Explicit Octree CFL Stability Bound (`dt_sub`)

```text
dt_sub << ( d_min^2 ) / max( K_fluid * kappa_fl_max, K_solid * mu_adv_max )
```

**Core idea:** Both Darcy fluid flow and solid-pressure cell pushing behave mathematically like pressure-diffusion equations whose explicit time-step limit shrinks with the **square** of the smallest octree box width (`d_min^2`), so deeply refined boxes require either a smaller global `dt` or faster internal sub-steps (`dt_sub = dt / n_sub`) to avoid pressure oscillations.

**Why it is shaped this way:**
- **Why `d_min^2` in the numerator:** In both Step 12.3 (`r_push_ij,s`) and Step 13.2 (`Q_raw_i_to_j / V_geom_i`), flux per unit volume scales with `Area_ij / (V_geom_i * d_ij) = d_ij^2 / (d_ij^3 * d_ij) = 1 / d_ij^2`. Every time an octree box splits 1-to-8 in Step 14, its side length `d_ij` cuts in half, which increases explicit flux stiffness by **4x** (`(1/2)^2 = 1/4`). The finest active box (`d_min`, bounded below by `V_min_box^(1/3)`) is always the strictest bottleneck.
- **Why `max(K_fluid * kappa_fl_max, K_solid * mu_adv_max)` in the denominator:** Check the physical units: `K_fluid` (`pressure`) times `kappa_fl_max` (`length^2 / (pressure * time)`) equals `length^2 / time` — an **effective fluid pressure-diffusion coefficient**! Likewise, `K_solid * mu_adv_max` is the **effective solid pressure-diffusion coefficient** (`length^2 / time`). Dividing `d_min^2` by the larger of the two gives the exact characteristic time (`time`) for a pressure wave to cross the smallest box.
- **Why sub-stepping (`dt_sub = dt / n_sub`) is offered:** Local biological events (cell division, drug decay, immune exhaustion) evolve over hours, whereas fluid pressure across tiny split boxes can stiffen to minutes. Running `n_sub` cheap mechanical/fluid sub-steps inside each outer Markov step keeps the simulation numerically stable without forcing you to run expensive Markov/PK updates every few seconds.

**Extreme-case checks:**
- *If `dt_sub` violates this bound:* Multiple high-pressure neighbors simultaneously dump more fluid or cells into a low-pressure box than it needs to equalize, causing it to overshoot past its neighbors and bounce back and forth (checkerboard pressure instability).
- *When `V_min_box` is lowered by 8x (one extra octree refinement level):* `d_min` halves, so `dt_sub` must be cut by **4x** (`n_sub` multiplied by `4`) to preserve the same stability margin.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `d_min` | Side length of the smallest active octree box (`>= V_min_box^(1/3)`) | Halving `d_min` shrinks the maximum stable explicit step `dt_sub` by `4x` |
| `K_fluid * kappa_fl_max` | Effective fluid pressure-diffusion coefficient (`length^2 / time`) | Stiffer fluid (`K_fluid`) or more permeable tissue (`kappa_fl_max`) speeds fluid equilibration and requires smaller `dt_sub` |
| `K_solid * mu_adv_max` | Effective solid pressure-diffusion coefficient (`length^2 / time`) | Stiffer solid tissue (`K_solid`) or faster cell advection (`mu_adv_max`) speeds solid pushing and requires smaller `dt_sub` |
| `dt_sub`, `n_sub` | Mechanical/fluid sub-step size and number of sub-steps per outer `dt` | Larger `n_sub` (smaller `dt_sub`) prevents checkerboard pressure oscillations on finely split octree grids |

---

### Intuition for Step 14: Adaptive 3D Grid (Octree Split and Merge)

*[<- Back to Step 14 Equations](#step-14-adaptive-3d-grid-octree-split-and-merge)*

---

#### Equation 14.1: Scale-Invariant Composite Grid Dissimilarity (`Dissim_ij` and `Het_i`)

**Master equations:**

```text
1) Cell-state composition distance (Total Variation):
   p_i,s(t)     = N_i,s(t) / N_tot_i(t)
   d_comp_ij(t) = 0.5 * Sum over s in Set_live of | p_i,s(t) - p_j,s(t) |    if N_tot_i > 0 and N_tot_j > 0
                = 0                                                           if N_tot_i = 0 and N_tot_j = 0
                = 1                                                           if exactly one of N_tot_i, N_tot_j is 0

2) Physical volume-fraction / packing distance:
   d_dens_ij(t) = min( 1, 0.5 * ( |phi_cell_i - phi_cell_j| + |phi_ecm_i - phi_ecm_j|
                                  + |phi_dead_i - phi_dead_j| + |phi_fluid_i - phi_fluid_j| ) )

3) Microenvironment / substance distance:
   d_conc_ij(t) = max over q in Set_sub of [ omega_ref_q * | h_q(t, i) - h_q(t, j) | ]

Combined pairwise dissimilarity & local heterogeneity score:
   Dissim_ij(t) = w_comp * d_comp_ij(t) + w_dens * d_dens_ij(t) + w_conc * d_conc_ij(t)
   Het_i(t)     = max over j in Nbr_i(t) of Dissim_ij(t)
```

**High-level structure:** Measure how sharply tissue changes across any shared face `(i, j)` along three independent axes — who is living there (Part A), how tightly packed the physical tissue phases are (Part B), and how steeply drugs/oxygen/signals change (Part C) — then blend them into a single `[0, 1]` score that never depends on box size (Part D).

##### Part A — Cell-State Composition Distance (`d_comp_ij`, Total Variation)

```text
p_i,s(t)     = N_i,s(t) / N_tot_i(t)
d_comp_ij(t) = 0.5 * Sum over s in Set_live of | p_i,s(t) - p_j,s(t) |    (with 0/1 empty-box guards)
```

- **Why this term exists:** Two neighboring boxes might have the exact same total cell density yet completely different biology (for example, a sensitive clone bordering a resistant clone, or tumor cells bordering healthy stroma). Comparing state fractions detects clonal and tumor-rim boundaries.
- **Why this math form:**
  - *Normalized proportions `p_i,s`:* Comparing fractions instead of raw counts `N_i,s` ensures a big coarse box does not look "different" from a small split box purely because the big box holds 8 times more cells.
  - *Factor of `0.5`:* Because `p_i` and `p_j` each sum to `1`, the maximum possible L1 sum is `2` (zero overlap between states). Multiplying by `0.5` maps Total Variation distance cleanly into `[0, 1]`, where `d_comp_ij` literally equals the fraction of the population that differs between boxes `i` and `j`.
  - *Explicit empty-box cases:* Prevents `0 / 0` when a necrotic core or fluid cavity has `N_tot = 0`; two empty boxes are identical (`0`), while a populated box next to a completely empty box is a maximal boundary (`1`).
- **Edge case:** If Box `i` has `100` cells (`50% A, 50% B`) and Box `j` has `10,000` cells (`50% A, 50% B`), `d_comp_ij = 0` — which is why Part B is needed alongside Part A.

##### Part B — Physical Volume-Fraction / Packing Distance (`d_dens_ij`)

```text
d_dens_ij(t) = min( 1, 0.5 * ( |phi_cell_i - phi_cell_j| + |phi_ecm_i - phi_ecm_j|
                               + |phi_dead_i - phi_dead_j| + |phi_fluid_i - phi_fluid_j| ) )
```

- **Why this term exists:** Composition alone (`d_comp_ij`) is blind to total cell packing, dense fibrotic ECM walls, necrotic core edges, and fluid pockets. Comparing volume fractions detects physical tissue interfaces.
- **Why this math form:** Dividing every physical phase volume by `V_geom_i` makes each `phi` dimensionless and scale-invariant across mixed octree box sizes. Because the four fractions normally sum close to `1`, multiplying their L1 difference by `0.5` puts `d_dens_ij` on the exact same `[0, 1]` scale as `d_comp_ij`, and `min(1, ...)` enforces a strict upper cap of `1` even if one box is temporarily overstuffed (`V_phys_i / V_geom_i > 1`).
- **Edge case:** A densely packed tumor box bordering a sparse necrotic or fluid-filled cavity yields a large `d_dens_ij`, triggering fine resolution right along the cavity edge.

##### Part C — Normalized Microenvironment Distance (`d_conc_ij`)

```text
d_conc_ij(t) = max over q in Set_sub of [ omega_ref_q * | h_q(t, i) - h_q(t, j) | ]
```

- **Why this term exists:** Even inside a uniform block of identical tumor cells, steep spatial cliffs in oxygen (the hypoxic boundary) or drug penetration (the treatment front) must be finely resolved so Step 7 hazards stay accurate.
- **Why this math form:**
  - *Using Hill responses `h_q` instead of raw `C_q`:* Different substances have totally different physical units and scales (nanomolar drugs vs. millimolar glucose), and concentration jumps far above saturation (`C_q >> EC50_q`) barely change cell behavior. Comparing `h_q in [0, 1]` cancels all units and focuses refinement specifically around `EC50_q`, where biological responses actually turn on or off.
  - *Using `max` over `q` instead of an average:* If 1 active drug has a razor-sharp penetration front while 10 other substances are flat, averaging across all substances would dilute the jump by 11x and miss the front. Taking `max` guarantees that a steep cliff in *any* important substance (`omega_ref_q > 0`) drives refinement.
- **Edge case:** Setting `omega_ref_q = 0` lets you ignore passive or unimportant substances when deciding where to spend grid resolution.

##### Part D — Weighted Blend and Local Heterogeneity Score (`Dissim_ij`, `Het_i`)

```text
Dissim_ij(t) = w_comp * d_comp_ij(t) + w_dens * d_dens_ij(t) + w_conc * d_conc_ij(t)
Het_i(t)     = max over j in Nbr_i(t) of Dissim_ij(t)
```

- **Why this term exists:** Condenses all three dissimilarity axes across all neighbor faces of box `i` into one scalar trigger (`Het_i`) for splitting and one pairwise score (`Dissim_ij`) for merging.
- **Why this math form:** Because `w_comp + w_dens + w_conc = 1` and each component sits in `[0, 1]`, `Dissim_ij` and `Het_i` are strictly bounded in `[0, 1]` regardless of how many cell states or drugs exist. Taking `max` over face neighbors `j in Nbr_i(t)` ensures a box sitting on a sharp front along *just one* of its 6 faces (like the tumor edge) still triggers refinement instead of being washed out by 5 uniform faces.
- **Edge case:** In completely uniform healthy tissue far from the tumor (`d_comp = d_dens = d_conc = 0`), `Het_i = 0`, keeping outer margin boxes coarse and cheap.

**How the parts interact:** Because every term in `Dissim_ij` compares box `i` to its *actual neighbors* `j` using intensive, dimensionless quantities, the metric avoids any circular attempt to invent sub-box heterogeneity out of a well-mixed box while giving one consistent `[0, 1]` ruler for both splitting (`Het_i > Het_split`) and merging (`Dissim_mm' < Dissim_merge`).

**Symbol Intuition Table (Shared Across Equation 14.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `d_comp_ij(t)` | A, D | Fraction of live cell-state mix that differs between neighbors `i` and `j` | High at clone borders and the tumor/stroma rim; `0` when state proportions match |
| `d_dens_ij(t)` | B, D | Difference in physical phase packing (cells, ECM, dead debris, fluid) | High at necrotic core borders, fibrotic walls, and cavity edges; `0` when packing matches |
| `d_conc_ij(t)` | C, D | Steepest weighted Hill-response jump across all active substances | High across hypoxic boundaries and drug/injection penetration fronts; `0` when concentrations are flat |
| `omega_ref_q` | C | Importance weight (`[0, 1]`) for refining on substance `q`'s front | `1` gives full refinement priority to `q`; `0` prevents `q` from triggering grid splits |
| `w_comp`, `w_dens`, `w_conc` | D | Trade-off weights (`sum = 1`) balancing clone, packing, and chemical fronts | Raising one weight biases octree refinement toward that feature |
| `Dissim_ij(t)`, `Het_i(t)` | D | Pairwise face dissimilarity and worst-face heterogeneity around box `i` | Drives 1-to-8 split when `Het_i > Het_split` and permits 8-to-1 merge when all sibling `Dissim_mm' < Dissim_merge` |

---

#### Equation 14.2: Slope-Limited Sub-Grid Gradient Reconstruction and Exact Conservation Weights (`u_m`, `w_split_m`)

**Master equations:**

```text
1) Neighbor-based gradient & bounds:
   Estimate grad_u_i = (gx, gy, gz) from u_j - u_i = dot( grad_u_i, x_box_j - x_box_i ) over j in Nbr_i(t)
   u_min = min( u_i, min over j in Nbr_i of u_j )
   u_max = max( u_i, max over j in Nbr_i of u_j )

2) Monotone slope-limited child density / concentration values (m = 1..8):
   u_m = u_i + psi_lim_i * dot( grad_u_i, x_box_m - x_box_i )
   Choose largest psi_lim_i in [0, 1] such that:   max( u_floor, u_min ) <= u_m <= u_max   for all m = 1..8

3) Exact conservation weights:
   w_split_m(u) = u_m / ( 8 * u_i )     if u_i > 0
                = 1 / 8                 if u_i = 0
```

**High-level structure:** When splitting one well-mixed cube into 8 sub-cubes, reconstruct a smooth tilted ramp across the 8 children from the surrounding neighbors (Part A), clamp the slope so it can never overshoot into fake peaks or negative densities, and turn the 8 child values into exact mass-conserving split fractions (Part B).

##### Part A — Neighbor-Reconstructed Gradient and Monotone Slope Limiter (`grad_u_i`, `psi_lim_i`, `u_m`)

```text
u_m = u_i + psi_lim_i * dot( grad_u_i, x_box_m - x_box_i )     (m = 1..8)
max( u_floor, u_min ) <= u_m <= u_max
```

- **Why this term exists:** Because each box is internally well-mixed, all spatial detail *inside* box `i` is absent — you cannot look inside box `i` to know which corner has more tumor cells. Splitting uniformly (`1/8` each) works, but creates blocky flat staircases across steep drug or tumor fronts. Looking at face neighbors `Nbr_i(t)` provides a non-circular, physically grounded estimate of which way the field slopes across box `i`.
- **Why this math form:**
  - *Least-squares gradient fit:* Works seamlessly even when box `i` borders a mix of coarse and fine neighbors at irregular center offsets `x_box_j - x_box_i`.
  - *Slope limiter `psi_lim_i in [0, 1]`:* A raw linear extrapolation near a sharp cliff (like `u_i = 0.05` next to `u_j = 0.90`) can easily predict a negative child density (`u_m < 0`) or a fake new maximum (`u_m > u_max`). Shrinking the slope by the largest `psi_lim_i in [0, 1]` that keeps every child inside `[max(u_floor, u_min), u_max]` guarantees **monotonicity** (zero spurious peaks, zero negative densities).
  - *Physical floor `u_floor`:* Setting `u_floor = 0` protects non-negativity of cells, ECM, debris, and concentrations, while setting `u_floor = VolFluid_min_i / V_geom_i` guarantees every single child box strictly satisfies `VolFluid_m >= VolFluid_min_m = VolFluid_min_i / 8` immediately after splitting!
- **Edge case:** If box `i` is a strict local peak or valley (`u_i = u_max` or `u_i = u_min`), any non-zero slope would push at least one child outside `[u_min, u_max]`, so `psi_lim_i` automatically drops to `0` and the split safely falls back to flat `u_m = u_i` (`w_split_m = 1/8`).

##### Part B — Exact Conservation Weights from Cube Symmetry (`w_split_m(u)`)

```text
w_split_m(u) = u_m / ( 8 * u_i )     if u_i > 0
             = 1 / 8                 if u_i = 0
```

- **Why this term exists:** Splitting a box changes only the spatial resolution — it must NEVER create or destroy a single cell, drop of water, or molecule of drug.
- **Why this math form:** Because the 8 child centers `x_box_m` of a cuboidal box sit in exact opposite pairs around parent center `x_box_i`, their offset vectors cancel identically: `Sum_{m=1..8} (x_box_m - x_box_i) = (0, 0, 0)`. Summing `u_m` over `m = 1..8` therefore kills the gradient term completely, leaving `Sum_{m=1..8} u_m = 8 * u_i` **exactly** for *any* `grad_u_i` and *any* `psi_lim_i`! Dividing `u_m` by `8 * u_i` automatically yields non-negative weights that sum identically to `1` (`Sum_{m=1..8} w_split_m(u) = 1`), with the `u_i = 0` branch preventing `0 / 0`.
- **Edge case:** If a slope runs steeply left-to-right across box `i`, the 4 right-hand children get `w_split_m > 1/8` and the 4 left-hand children get `w_split_m < 1/8`, preserving the continuous front smoothly while conserving `100%` of the parent's total amount.

**How the parts interact:** Part A uses neighbor geometry to preserve smooth gradients across octree refinement without ever violating positivity or the fluid floor, and Part B exploits 3D octree symmetry so exact conservation holds algebraically without needing any ad-hoc renormalization patch.

**Symbol Intuition Table (Shared Across Equation 14.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `grad_u_i` | A | Estimated 3D slope of density or concentration field `u` across box `i` | Steeper slope tilts more mass toward the high-side children; `(0, 0, 0)` gives uniform `1/8` split |
| `u_min`, `u_max` | A | Local neighborhood lower and upper bounds across box `i` and `Nbr_i` | Defines the safe monotone window preventing fake new peaks or valleys on split |
| `u_floor` | A | Hard physical minimum density (`0` normally; `VolFluid_min_i / V_geom_i` for fluid) | Guarantees every child box starts strictly above its physical non-negativity / fluid floor |
| `psi_lim_i` | A | Monotone slope limiter scaling `grad_u_i` inside `[0, 1]` | `1` keeps full linear ramp; `0` flattens to uniform `1/8` split at local peaks/valleys |
| `w_split_m(u)` | B | Exact fraction of parent box `i`'s total quantity assigned to child `m` | Always `>= 0` and sums identically to `1` over `m = 1..8` |

---

#### Equation 14.3: 1-to-8 Octree Splitting Triggers and Conservative State Transfer

**Master equations:**

```text
Split trigger (both required):
  V_geom_i > V_min_box   AND   ( Het_i(t) > Het_split  OR  cancer enters coarse margin  OR  active depot i in Set_loc_q / R_CAR_inj > 0 )

Conservative transfer to children m = 1..8:
  V_geom_m = V_geom_i / 8,   VolFluid_min_m = VolFluid_min_i / 8,   AV_q(m) = AV_q(i) / 8
  w_inj_q,m = w_inj_q,i / 8,   w_CAR_m = w_CAR_i / 8   (keeping Sum_m w_inj_q,m = w_inj_q,i, Sum_m w_CAR_m = w_CAR_i)

  Integer cells & lagged deaths:
    ( N_1,s, ..., N_8,s )                 ~ Multinomial( N_i,s, ( w_split_1(N_s/V_geom), ..., w_split_8(N_s/V_geom) ) )
    ( TrueDeath_1,s, ..., TrueDeath_8,s ) ~ Multinomial( TrueDeath_i,s, ( w_split_1(TrueDeath/V_geom), ..., w_split_8(TrueDeath/V_geom) ) )
    cellSize_m,s = cellSize_i,s

  Continuous immune pools & volumes:
    X_m = w_split_m(X / V_geom) * X_i     for X in {Mac, E_A, E_X, E_CAR_A, E_CAR_X, ECMamt, VolFluid, VolDead, VolOther}

  PK substance amounts:
    If i in (Set_Nc \ Set_loc_q) and q in (Set_sub_dyn U Set_sub_homeo):   Amt_q(t, m) = C_q(t, c) * AV_q(m)
    Else:                                                                   Amt_q(t, m) = C_q_m * AV_q(m)
```

**High-level structure:** Split a coarse fixed cube into 8 equal sub-cubes strictly where high spatial accuracy matters (Part A), move discrete integer cell and death counts using Multinomial draws so counts stay exact integers (Part B), and split continuous immune pools, tissue volumes, and PK drug mass with zero leakage (Part C).

##### Part A — Refinement Triggers and Resolution Floor (`V_min_box`, `Het_split`)

```text
V_geom_i > V_min_box   AND   ( Het_i(t) > Het_split  OR  cancer enters coarse margin  OR  active depot )
```

- **Why this term exists:** On a fixed Eulerian grid, splitting is NOT caused by box swelling — it is a smart computational microscope that zooms in on steep biological fronts (`Het_i > Het_split`), newly invaded healthy margin boxes, and localized needle depots (`Set_loc_q`, `R_CAR_inj > 0`) while keeping uniform background tissue coarse.
- **Why this math form:** Enforcing `V_geom_i > V_min_box` sets a hard resolution floor for two vital reasons: (1) physically, boxes must stay large enough to hold macroscopic tissue mixtures and well-defined local concentrations; (2) numerically, Step 13.4's CFL timestep shrinks by 4x per refinement level, so `V_min_box` caps the worst-case timestep stiffness (`d_min >= V_min_box^(1/3)`). Optional **2:1 balance** prevents a coarse box from touching 16 tiny boxes on one face, keeping neighbor gradients clean.
- **Edge case:** Even if `Het_i = 1` across a razor-sharp surgical margin, once a box hits `V_geom_i <= V_min_box` it stops subdividing further.

##### Part B — Exact Integer Conservation for Cells and Lagged Deaths (Multinomial Split)

```text
( N_1,s, ..., N_8,s )                 ~ Multinomial( N_i,s, ( w_split_1(N_s/V_geom), ..., w_split_8(N_s/V_geom) ) )
( TrueDeath_1,s, ..., TrueDeath_8,s ) ~ Multinomial( TrueDeath_i,s, ( w_split_1(TrueDeath/V_geom), ..., w_split_8(TrueDeath/V_geom) ) )
cellSize_m,s = cellSize_i,s
```

- **Why this term exists:** Multiplying `w_split_m * N_i,s` deterministically produces non-integer numbers (like `1.37` resistant cells per child), which breaks Step 8's and Step 12's integer Multinomial/Binomial draws. Meanwhile, because Step 14 runs at the end of the step (Step 21 Step 5) and the *next* step's Step 1a reads `TrueDeath_i,s` for `Prod_lysis` and `Ag_tot`, failing to split `TrueDeath_i,s` would silently erase that step's death alarm signal when parent `i` becomes inactive.
- **Why this math form:** Sampling a single Multinomial draw with probabilities `(w_split_1, ..., w_split_8)` guarantees:
  1. Every child receives a non-negative integer count (`N_m,s >= 0`).
  2. Total cell count is conserved strictly (`Sum_{m=1..8} N_m,s = N_i,s`).
  3. Because every child inherits `cellSize_m,s = cellSize_i,s`, total live cellular volume is also conserved identically (`Sum_{m=1..8} VolCell_m = VolCell_i`).
- **Edge case:** If parent `i` holds a single lone resistant mutant (`N_i,s = 1`), the Multinomial draw places that whole cell into exactly one of the 8 children (biased toward the higher-weight side) instead of smearing `1/8` of a cell everywhere.

##### Part C — Exact Continuous Volume, Intensive Parameter, and PK Mass Conservation

```text
X_m = w_split_m(X / V_geom) * X_i     for continuous volumes & immune pools
If i in (Set_Nc \ Set_loc_q) and q in (Set_sub_dyn U Set_sub_homeo):   Amt_q(t, m) = C_q(t, c) * AV_q(m)
Else:                                                                   Amt_q(t, m) = C_q_m * AV_q(m)
```

- **Why this term exists:** Extensive quantities (volumes, dry ECM mass, immune counts, drug amounts, and needle depot weights `w_inj_q,i`, `w_CAR_i`) must sum across the 8 children back to the parent's exact value, while **intensive** tissue properties (`K_part_q`, `k_vasc_q`, `D_eff_q`, `L_vasc`, `L_lymph`, `s_Mac`, `k_auto`, `kappa_fl_0`, `phi_max`, `k_inf`, `k_eff`, `ECMspecVol`) describe local material density/conductance per unit volume and must stay unchanged when cut into 8 pieces.
- **Why this math form:**
  - *Separate `Set_Nc \ Set_loc_q` vs. `Else` branch for PK:* Inside the lumped well-perfused pool, every child inherits `C_q(t, c)` and `AV_q(m) = AV_q(i) / 8`, so `Sum_m Amt_q(t, m) = Amt_q(t, i)` and central totals `AV_q(c)`, `Amt_q(t, c)` remain untouched. Inside `Set_Np`, `Set_loc_q` (crucially avoiding the `Set_Nc` shortcut on active needle depots!), or Category 3 (`MMP`, `acid`, `lysis`), reconstructing `C_q_m` on `C_q` gives `Sum_m (C_q_m * AV_q(i) / 8) = C_q(t, i) * AV_q(i) = Amt_q(t, i)` identically.
  - *Dynamic `AV_q(m)` safeguard:* If the optional dynamic `AV_q` extension is active (making `AV_q(m)` unequal across children), dividing by `Sum_{m'} [C_q_m' * AV_q(m')]` restores exact mass conservation.
- **Edge case:** Splitting parent `i` leaves total tumor cell count, total immune count, total `V_phys`, and total drug mass `Amt_q` invariant to machine precision.

**How the parts interact:** Parts A, B, and C guarantee that adaptive mesh refinement is purely a **numerical precision upgrade** — the underlying physical quantities never jump, leak, or drift just because a cube was subdivided into 8 smaller cubes.

**Symbol Intuition Table (Shared Across Equation 14.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `V_min_box` | A | Minimum permitted octree box volume (resolution floor) | Smaller `V_min_box` gives sharper spatial detail at the cost of more boxes and a 4x smaller CFL step per level |
| `Het_split` | A | Heterogeneity threshold triggering a 1-to-8 split (`0 < Het_split < 1`) | Lower `Het_split` refines more aggressively across gentler gradients; higher values keep the grid coarser |
| `AV_q(m) = AV_q(i) / 8` | C | Child apparent PK distribution volume under piecewise-constant `K_part_q` | Sums identically to `AV_q(i)`, keeping `AV_q(c)` and total drug mass unchanged |
| `w_inj_q,m`, `w_CAR_m` | C | Child shares of active intratumoral drug or CAR-T depot weights | Summing to parent weight keeps total injected dose/rate conserved when a depot box splits |
| `TrueDeath_m,s(t, mode)` | B | Child share of the current step's lagged death count | Preserves next step's `Prod_lysis` (Step 17c) and `Ag_tot` (Step 18a) seamlessly across a split |

---

#### Equation 14.4: 8-to-1 Octree Merging Gates and Conservative Coarsening (`m = 1..8 -> P`)

**Master equations:**

```text
All 5 merge gates must hold simultaneously for complete sibling group m = 1..8 sharing parent P:
  1) All 8 siblings are active leaf boxes AND V_geom_P = Sum_{m=1..8} V_geom_m <= V_max_box
  2) Perfusion lock: all 8 in Set_Nc, OR all 8 in Set_Np
  3) Injection lock: for every q, all 8 in Set_loc_q, OR none in Set_loc_q
  4) Hysteresis homogeneity: Dissim_mm'(t) < Dissim_merge   for every adjacent sibling pair (m, m')   (Dissim_merge < Het_split)
  5) 2:1 balance check (if enabled)

Conservative transfer from siblings m = 1..8 to parent P:
  Integer cells & volume-conserving cell sizes:
    N_P,s(t)        = Sum_{m=1..8} N_m,s(t)
    cellSize_P,s(t) = [ Sum_{m=1..8} ( N_m,s(t) * cellSize_m,s(t) ) ] / N_P,s(t)   if N_P,s(t) > 0
                    = ( 1 / 8 ) * Sum_{m=1..8} cellSize_m,s(t)                     if N_P,s(t) = 0
    TrueDeath_P,s   = Sum_{m=1..8} TrueDeath_m,s

  Continuous volumes, immune pools & ECM specific volume:
    X_P          = Sum_{m=1..8} X_m      for X in {Mac, E_A, E_X, E_CAR_A, E_CAR_X, ECMamt, VolECM, VolFluid, VolDead, VolOther, w_inj_q, w_CAR}
    ECMspecVol_P = VolECM_P / ECMamt_P   if ECMamt_P > 0   else (1 / 8) * Sum_{m=1..8} ECMspecVol_m

  PK mass-conserving concentration merge:
    AV_q(P)    = Sum_{m=1..8} AV_q(m)
    Amt_q(t,P) = Sum_{m=1..8} Amt_q(t, m)
    C_q(t, P)  = Amt_q(t, P) / AV_q(P) = [ Sum_{m=1..8} ( C_q(t, m) * AV_q(m) ) ] / [ Sum_{m=1..8} AV_q(m) ]
```

**High-level structure:** After splitting finishes, collapse flat 8-sibling groups back into one coarser parent cube `P` only when all five structural/hysteresis locks pass (Part A), while weighting merged cell sizes, ECM specific volumes, and drug concentrations so total physical volume and drug mass are conserved identically (Parts B and C).

##### Part A — The Five Merge Gates and Hysteresis (`Dissim_merge < Het_split`)

```text
Complete 8-sibling leaf group + V_geom_P <= V_max_box + same Set_Nc/Set_Np + same Set_loc_q + Dissim_mm' < Dissim_merge + 2:1 balance
```

- **Why this term exists:** As a tumor shrinks under therapy or a needle depot washes out, previously steep regions flatten out and no longer need fine boxes. Merging reclaims compute speed — but reckless merging would create jagged non-cuboidal shapes, blend incompatible PK regimes, or cause boxes to split and re-merge every single step.
- **Why this math form:**
  - *Complete 8-sibling octree group:* Guarantees every merged box `P` remains a clean fixed cuboid with trivial face areas `Area_ij` and center distances `d_ij`. (And running merges *after* splits fixes any temporary over-refinement without blocking newly needed splits.)
  - *Perfusion (`Set_Nc / Set_Np`) and injection (`Set_loc_q`) boundary locks:* Boxes in `Set_Nc \ Set_loc_q` obey the algebraic blood shortcut `C_q = C_q(t, c)`, while boxes in `Set_Np` or `Set_loc_q` obey differential equations. Never merging across those boundaries keeps the PK compartment partition mathematically clean.
  - *Hysteresis (`Dissim_merge < Het_split`, e.g., `0.5 * Het_split`):* Creates a deadband between splitting and merging. If `Dissim_merge` equaled `Het_split`, tiny random Multinomial cell fluctuations around the threshold would make boxes chatter (split $\to$ merge $\to$ split) endlessly.
- **Edge case:** Under Surgery Option A2 (Step 20a), deleting excised boxes breaks incomplete sibling groups touching the stitched seam, so those incomplete groups automatically fail Gate 1 and stay locked against merges.

##### Part B — Exact Volume-Conserving `cellSize_P,s` and `ECMspecVol_P`

```text
cellSize_P,s(t) = [ Sum_{m=1..8} ( N_m,s(t) * cellSize_m,s(t) ) ] / N_P,s(t)   (if N_P,s > 0)
ECMspecVol_P    = VolECM_P / ECMamt_P                                          (if ECMamt_P > 0)
```

- **Why this term exists:** Even when 8 sibling boxes are similar enough to merge, their individual cell sizes `cellSize_m,s` (or ECM hydration `ECMspecVol_m`) can differ slightly due to subtle local drug differences. Taking a naive unweighted average `(1/8) * Sum cellSize_m,s` would silently create or destroy physical cellular volume whenever cell counts `N_m,s` differ across the 8 siblings.
- **Why this math form:** Weighting `cellSize_m,s` by each sibling's exact count `N_m,s` (and defining `ECMspecVol_P = VolECM_P / ECMamt_P`) makes `N_P,s * cellSize_P,s = Sum_m (N_m,s * cellSize_m,s)` and `ECMamt_P * ECMspecVol_P = Sum_m VolECM_m` hold **identically**. Every extensive volume (`VolCell_P`, `VolECM_P`, `VolFluid_P`, `VolDead_P`, `VolOther_P`) therefore sums cleanly to `V_phys_P = Sum_m V_phys_m`, and `VolFluid_P >= Sum_m VolFluid_min_m = VolFluid_min_P` is preserved automatically.
- **Edge case:** When `N_P,s = 0` or `ECMamt_P = 0`, the explicit `Else` branch falls back to the simple sibling average `(1/8) * Sum`, avoiding `0 / 0` cleanly.

##### Part C — Apparent-Volume-Weighted PK Concentration Merge (`C_q(t, P)`)

```text
AV_q(P)    = Sum_{m=1..8} AV_q(m)
Amt_q(t,P) = Sum_{m=1..8} Amt_q(t, m)
C_q(t, P)  = Amt_q(t, P) / AV_q(P) = [ Sum_{m=1..8} ( C_q(t, m) * AV_q(m) ) ] / [ Sum_{m=1..8} AV_q(m) ]
```

- **Why this term exists:** Weighting merged concentration by total geometric volume `V_geom_m` fails whenever siblings have slightly different partition coefficients `K_part_q(m)` (or different dynamic `AV_q(m)`), silently creating or destroying drug molecules on merge.
- **Why this math form:** Summing substance mass `Amt_q(t, m)` and apparent distribution volume `AV_q(m)` first, then dividing `Amt_q(t, P) / AV_q(P)`, guarantees exact substance mass conservation on every merge. Effective partition coefficient `K_part_q(P) = AV_q(P) / V_geom_P` updates consistently.
- **Edge case:** If all 8 siblings lie in `Set_Nc \ Set_loc_q` for a blood-supplied substance (`C_q(t, m) = C_q(t, c)` for every `m`), then `C_q(t, P) = C_q(t, c)` identically and central blood totals `AV_q(c)`, `Amt_q(t, c)` do not change by a single bit.

**How the parts interact:** Merging is the exact conservative inverse of splitting — Gates 1–5 ensure coarsening only happens on safe, flat, PK-compatible cuboids without oscillatory chattering, while count-, mass-, and `AV_q`-weighted averages keep every physical conservation law unbroken.

**Symbol Intuition Table (Shared Across Equation 14.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `V_max_box` | A | Maximum permitted merged box volume (coarseness ceiling) | Larger `V_max_box` allows huge uniform healthy margins to merge aggressively for speed |
| `Dissim_merge` | A | Maximum sibling dissimilarity allowing an 8-to-1 merge (`< Het_split`) | Smaller gap to `Het_split` risks split-merge chatter; wider hysteresis (`~0.5 * Het_split`) stabilizes the mesh |
| `cellSize_P,s(t)` | B | Count-weighted merged average cell volume of state `s` in parent `P` | Guarantees `VolCell_P = Sum_m VolCell_m` identically on merge |
| `ECMspecVol_P` | B | Mass-weighted merged hydrated ECM specific volume in parent `P` | Guarantees `VolECM_P = Sum_m VolECM_m` identically on merge |
| `AV_q(P)`, `C_q(t, P)` | C | Summed apparent PK volume and `AV_q`-weighted merged concentration | Guarantees total drug mass `Amt_q(t, P) = Sum_m Amt_q(t, m)` is strictly conserved |

---

### Intuition for Step 15: Systemic Organ Toxicity and Clearance Feedback

*[<- Back to Step 15 Equations](#step-15-systemic-organ-toxicity-and-clearance-feedback)*

---

#### Equation 15.1: Generalized Friberg Stem-Cell Transit Model (Fast-Renewing Healthy Tissues)

**Master equations:**

```text
E_inhib_u(t) = min( 1, max( 0,
    Sum over q in Set_sub_dyn of [ Emax_in_u,q * h_u,q(C_q(t, comp_u)) ]
  + Sum over q < r in Set_sub_dyn of [ Emax_in_int_u,q,r * h_u,q(C_q(t, comp_u)) * h_u,r(C_r(t, comp_u)) ]
  + E_crs_u * h_CRS_eff(t) ) )

E_kill_u(t)  = max( 0,
    Sum over q in Set_sub_dyn of [ Emax_kl_u,q * h_u,q(C_q(t, comp_u)) ]
  + Sum over q < r in Set_sub_dyn of [ Emax_kl_int_u,q,r * h_u,q(C_q(t, comp_u)) * h_u,r(C_r(t, comp_u)) ] )

dStem_u / dt    = k_tr_u * Stem_u(t) * ( 1 - E_inhib_u(t) ) * ( W_u0 / max(W_u(t), eps_u) )^gamma_u
                - ( k_tr_u + E_kill_u(t) ) * Stem_u(t)

dTr_u,1 / dt    = k_tr_u * ( Stem_u(t) - Tr_u,1(t) )
dTr_u,idx / dt  = k_tr_u * ( Tr_u,(idx-1)(t) - Tr_u,idx(t) )     for idx = 2, 3, ..., m_tr_u
dW_u / dt       = k_tr_u * Tr_u,m_tr_u(t) - k_circ_u * W_u(t)

Healthy steady state & transit lag:
  Stem_u0 = Tr_u,1_0 = ... = Tr_u,m_tr_u_0 = ( k_circ_u / k_tr_u ) * W_u0
  MTT_u   = ( m_tr_u + 1 ) / k_tr_u
  Safety constraint:  W_u(t) >= W_u_crit     for all t in [0, T]
```

**High-level structure:** Chemotherapy and inflammatory storms hit fast-dividing stem cells (`Stem_u`, Part A), while mature functional cells (`W_u`) only drop days later after an empty wave travels down a multi-stage maturation conveyor belt (`Tr_u,1 -> ... -> Tr_u,m_tr_u`, Part C), triggering a homeostatic rebound signal `(W_u0 / W_u)^gamma_u` that speeds stem-cell recovery once blood counts fall (Part B).

##### Part A — Separated Cytostatic Inhibition (`E_inhib_u`) vs. Cytotoxic Kill (`E_kill_u`)

```text
E_inhib_u(t) = min( 1, max( 0, Sum Emax_in_u,q * h_u,q + Sum Emax_in_int_u,q,r * h_u,q * h_u,r + E_crs_u * h_CRS_eff(t) ) )
E_kill_u(t)  = max( 0, Sum Emax_kl_u,q * h_u,q + Sum Emax_kl_int_u,q,r * h_u,q * h_u,r )
```

- **Why this term exists:** Fast-renewing tissues like bone marrow and gut lining are harmed in two distinct ways: cytostatic drugs and severe CAR-T cytokine storms (`E_crs_u * h_CRS_eff`, capturing ICAHT hematotoxicity) freeze stem-cell division (`E_inhib_u`), while strongly cytotoxic drugs directly kill existing stem cells (`E_kill_u`).
- **Why this math form:**
  - *Why `E_inhib_u` is clamped strictly to `[0, 1]` (`min(1, max(0, ...))`):* Without the `max(0, ...)` floor, strong two-drug antagonism (`Emax_in_int < 0`) would make `1 - E_inhib_u > 1`, causing chemotherapy to *stimulate* stem-cell division. Without the `min(1, ...)` ceiling, strong drug combinations (`E_inhib_u > 1`) would flip `(1 - E_inhib_u)` negative inside `dStem_u / dt` — which would then get multiplied by the huge rebound factor `(W_u0 / W_u)^gamma_u` and artificially *amplify* stem-cell death when blood counts are low!
  - *Why `E_kill_u` sits outside the rebound term:* Placing direct cytotoxic killing inside `-(k_tr_u + E_kill_u) * Stem_u` ensures homeostatic rebound only amplifies *regrowth*, never drug-induced cell death.
- **Edge case:** Setting `E_kill_u = 0` and `E_crs_u = 0` recovers purely cytostatic suppression (the classic Friberg 2002 form); setting `E_crs_u = 0` for non-marrow tissues like `GI_mucosa` keeps CRS hematotoxicity confined to blood lineages.

##### Part B — Stem-Cell Self-Renewal and Homeostatic Rebound (`dStem_u / dt`)

```text
dStem_u / dt = k_tr_u * Stem_u(t) * ( 1 - E_inhib_u(t) ) * ( W_u0 / max(W_u(t), eps_u) )^gamma_u
             - ( k_tr_u + E_kill_u(t) ) * Stem_u(t)
```

- **Why this term exists:** In a healthy body, stem cells replace themselves at the exact rate they exit into maturation (`k_tr_u * Stem_u`). When blood counts `W_u` crash below healthy baseline `W_u0`, endogenous growth factors (like G-CSF for neutrophils or EPO for RBCs) surge and force surviving stem cells to divide much faster than normal to rebuild the tissue.
- **Why this math form:**
  - *Feedback ratio `(W_u0 / max(W_u, eps_u))^gamma_u`:* At healthy baseline (`W_u = W_u0`), the ratio equals `1`, so production balances exit (`dStem_u / dt = 0`). When `W_u < W_u0`, the ratio rises above `1` (tuned by exponent `gamma_u`), creating both rapid recovery and the realistic slight **rebound overshoot** above `W_u0` seen clinically after chemo cycles.
  - *Zero floor `max(W_u, eps_u)`:* Prevents `W_u0 / 0` numerical blow-up if an extreme test dose drives `W_u -> 0` during schedule optimization.
- **Edge case:** When `E_inhib_u = 1` (complete mitotic arrest), proliferation drops cleanly to `0`, and `Stem_u` drains away at rate `-(k_tr_u + E_kill_u) * Stem_u` without ever turning negative.

##### Part C — Maturation Transit Pipeline, Lag Time, and Generalized Steady State (`Tr_u`, `W_u`, `MTT_u`)

```text
dTr_u,1 / dt    = k_tr_u * ( Stem_u(t) - Tr_u,1(t) )
dTr_u,idx / dt  = k_tr_u * ( Tr_u,(idx-1)(t) - Tr_u,idx(t) )     for idx = 2, ..., m_tr_u
dW_u / dt       = k_tr_u * Tr_u,m_tr_u(t) - k_circ_u * W_u(t)

Stem_u0 = Tr_u,1_0 = ... = Tr_u,m_tr_u_0 = ( k_circ_u / k_tr_u ) * W_u0
MTT_u   = ( m_tr_u + 1 ) / k_tr_u
```

- **Why this term exists:** After a chemotherapy dose, a patient's white blood cells do not crash on Day 1 — mature cells already in the pipeline keep entering the bloodstream for days, so counts bottom out (nadir) 7–14 days later for neutrophils (or 3–7 days for GI/oral mucosa). A single 1-compartment ODE cannot produce that delayed dip.
- **Why this math form:**
  - *Chain of `m_tr_u` transit boxes:* Mathematically creates an Erlang-distributed maturation delay with mean transit time `MTT_u = (m_tr_u + 1) / k_tr_u`, delaying the nadir realistically using just one rate parameter `k_tr_u`.
  - *Allowing `k_circ_u != k_tr_u`:* Classic Friberg (2002) sets `k_circ_u = k_tr_u` for short-lived neutrophils, which gives `Stem_u0 = W_u0`. Decoupling `k_circ_u` lets the exact same template model long-lived mature cells like RBCs (~120 days) or platelets (~7–10 days) alongside fast-shedding mucosa, with exact baseline steady state `(k_circ_u / k_tr_u) * W_u0` (setting every derivative to `0` yields `k_tr_u * Tr_u,m_tr_u_0 = k_circ_u * W_u0`).
- **Edge case:** Setting `u = neutrophils`, `m_tr_u = 3`, `k_tr_u = k_circ_u`, and `E_kill_u = 0` reproduces the exact 5-compartment clinical Friberg model.

**How the parts interact:** Because `W_u` lags behind `Stem_u` by `MTT_u`, giving a second chemo dose too soon catches `Stem_u` before it has recovered, causing cumulative bone-marrow collapse (`W_u < W_u_crit`) AND starving the tumor of cleanup macrophages (`Mac_i` in Step 11.6) and adaptive T-cell replenishment (`E_c` in Step 18a) via the normalized marrow ratio `W_marrow(t) / W_marrow0`.

**Symbol Intuition Table (Shared Across Equation 15.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `E_inhib_u(t)`, `E_kill_u(t)` | A, B | Stem-cell division arrest (`[0, 1]`) vs. direct stem-cell killing rate (`1 / time`) | Higher values deepen the delayed count nadir; `0` lets tissue return smoothly to `W_u0` |
| `E_crs_u` | A | Sensitivity of bone-marrow stem cells to systemic CAR-T CRS storm (`h_CRS_eff`) | Positive values capture prolonged post-CAR-T cytopenias (ICAHT); `0` for gut/oral mucosa |
| `k_tr_u`, `m_tr_u`, `MTT_u` | B, C | Maturation transit speed, number of pipeline stages, and mean delay `(m_tr_u + 1) / k_tr_u` | Smaller `k_tr_u` or larger `m_tr_u` pushes the toxicity nadir further out in time |
| `k_circ_u` | C | Natural clearance / shedding rate of mature functional cells `W_u` | Smaller `k_circ_u` models long-lived mature pools (RBCs/platelets) that drop more gradually |
| `gamma_u`, `eps_u` | B | Homeostatic rebound strength (`> 0`) and tiny zero-division floor | Higher `gamma_u` speeds recovery and increases post-nadir overshoot; `0` turns off rebound |
| `W_u0`, `W_u_crit` | B, C | Healthy baseline count and clinical minimum safety floor | Defines the hard safety constraint `W_u(t) >= W_u_crit` for treatment optimization |

---

#### Equation 15.2: Slow or Non-Dividing Healthy Organ Damage (`dDmg_org / dt`)

**Master equations:**

```text
h_org_q(t) = ( C_q(t, comp_org)^hill_org_q ) / ( EC50_org_q^hill_org_q + C_q(t, comp_org)^hill_org_q )

DmgRate_chem_org(t) = max( 0,
    Sum over q in Set_sub_dyn of [ kap_org_q * h_org_q(t) ]
  + Sum over q < r in Set_sub_dyn of [ kap_org_int_q,r * h_org_q(t) * h_org_r(t) ] )

DmgRate_irAE_org(t) = kap_irAE_org * ( E_c(t) / E_c0 )
                    * ( c_ctla_org * h_CTLA4(t, c) + c_pd1_org * h_PD1(t, c)
                        + c_dual_org * h_CTLA4(t, c) * h_PD1(t, c) )
                    * ( 1 - eta_dex_irAE * h_dex(t, c) )

DmgRate_off_org(t)  = kap_off_org * alpha_CAR_org * ( E_CAR_c(t) / (K_off_org + E_CAR_c(t)) )

DmgRate_crs_org(t)  = kap_crs_org * h_CRS_eff(t)
                    * ( 1 + c_car_bbb_org * ( E_CAR_c(t) / (K_bbb_org + E_CAR_c(t)) ) )

dDmg_org / dt = DmgRate_chem_org(t) + DmgRate_irAE_org(t) + DmgRate_off_org(t) + DmgRate_crs_org(t)
              - k_rep_org * Dmg_org(t)

Safety constraint:  Dmg_org(t) <= Dmg_org_max     for all t in [0, T] and all modeled organs org
```

**High-level structure:** `Rate of organ injury = (Part A: Chemo & toxic metabolites) + (Part B: Checkpoint autoimmune inflammation) + (Part C: CAR-T off-tumor attack) + (Part D: CRS / ICANS storm stress) - (Part E: Natural organ healing)`, normalized so `0` is completely healthy and `Dmg_org_max = 1` is the clinical dose-limiting threshold.

##### Part A — Direct Chemotherapy and Toxic Metabolite Injury (`DmgRate_chem_org`)

```text
DmgRate_chem_org(t) = max( 0, Sum kap_org_q * h_org_q(t) + Sum over q < r of kap_org_int_q,r * h_org_q(t) * h_org_r(t) )
```

- **Why this term exists:** Organs like heart (anthracyclines / doxorubicinol), kidneys (cisplatin), liver, and peripheral nerves (taxanes) suffer direct chemical injury rather than stem-cell maturation lag.
- **Why this math form:** Evaluating `h_org_q` at `comp_org = c` for well-perfused organs (heart, liver, kidney) and `comp_org = p_body` for slow-equilibrating peripheral nerves matches real exposure kinetics. Using organ-specific `EC50_org_q` and saturating Hill curves bounds injury rate cleanly, while pairwise `kap_org_int_q,r` (clamped by `max(0, ...)`) captures compounded two-drug organ toxicity without ever producing negative injury.
- **Edge case:** Setting `kap_org_q = 0` for non-toxic substances (or drugs that spare `org`) turns off that drug's contribution cleanly; replacing `h_org_q` with raw `C_q` recovers a linear cumulative AUC exposure model when saturation thresholds are unknown.

##### Part B — Checkpoint Inhibitor Autoimmune Injury (`DmgRate_irAE_org`)

```text
DmgRate_irAE_org(t) = kap_irAE_org * ( E_c(t) / E_c0 )
                    * ( c_ctla_org * h_CTLA4(t, c) + c_pd1_org * h_PD1(t, c)
                        + c_dual_org * h_CTLA4(t, c) * h_PD1(t, c) )
                    * ( 1 - eta_dex_irAE * h_dex(t, c) )
```

- **Why this term exists:** Systemic checkpoint inhibitors remove the immune system's self-tolerance brakes, causing autoimmune colitis (`gut`), pneumonitis (`lung`), hepatitis (`liver`), or myocarditis (`heart`) — the primary clinical dose limit of immunotherapy.
- **Why this math form:**
  - *Scaled by `E_c(t) / E_c0`:* Autoimmune organ attack requires circulating T cells (`E_c`); a deeply lymphodepleted patient experiences less T-cell-driven irAE, while an expanded systemic T-cell pool raises risk proportionally.
  - *Explicit dual-blockade synergy `c_dual_org * h_CTLA4 * h_PD1`:* Clinically, combining anti-CTLA-4 and anti-PD-1 triggers far higher severe irAE rates than adding the two single agents alone.
  - *Driven by central plasma `h_CTLA4(t, c)`, `h_PD1(t, c)` and suppressed by steroids `(1 - eta_dex_irAE * h_dex(t, c))`:* Directly captures both steroid rescue (`dex`) and the systemic-safety advantage of **direct intratumoral injection** (Step 10), which achieves high local tumor concentrations while keeping systemic `C_q(t, c)` low.
- **Edge case:** With no systemic checkpoint drugs (`h_CTLA4 = h_PD1 = 0`), `DmgRate_irAE_org = 0` identically.

##### Part C — CAR-T On-Target, Off-Tumor Organ Injury (`DmgRate_off_org`)

```text
DmgRate_off_org(t) = kap_off_org * alpha_CAR_org * ( E_CAR_c(t) / (K_off_org + E_CAR_c(t)) )
```

- **Why this term exists:** Unlike blood cancers (where target CD19 sits mainly on expendable B cells), solid-carcinoma surface markers are frequently expressed at low levels on vital healthy organs (such as lung, heart, or gut), creating potentially fatal on-target, off-tumor CAR-T attack.
- **Why this math form:** Multiplying by healthy organ target expression `alpha_CAR_org in [0, 1]` turns injury strictly off (`0`) on organs lacking the marker, while Michaelis-Menten saturation `E_CAR_c / (K_off_org + E_CAR_c)` caps injury rate realistically even if circulating CAR-T cells expand tenfold. Driving it via circulating blood CAR-T (`E_CAR_c`) automatically rewards locoregional intratumoral CAR-T delivery (Step 19), which keeps initial blood `E_CAR_c` lower than IV infusion.
- **Edge case:** If `alpha_CAR_org = 0` or no CAR-T cells are circulating (`E_CAR_c = 0`), `DmgRate_off_org = 0`.

##### Part D — CRS Organ Stress and Blood-Brain Barrier Breakdown (`DmgRate_crs_org`)

```text
DmgRate_crs_org(t) = kap_crs_org * h_CRS_eff(t) * ( 1 + c_car_bbb_org * ( E_CAR_c(t) / (K_bbb_org + E_CAR_c(t)) ) )
```

- **Why this term exists:** Severe systemic cytokine storms (`h_CRS_eff` from Step 16) cause capillary leak and stress across heart, kidney, and lungs — and specifically disrupt the blood-brain barrier (`org = neuro`), allowing circulating CAR-T cells to enter the CNS and trigger neurotoxicity (**ICANS**).
- **Why this math form:** `h_CRS_eff(t)` acts as the master gate (if tocilizumab or steroids keep `h_CRS_eff` near `0`, CRS organ injury shuts down). For `org = neuro`, setting `c_car_bbb_org > 0` amplifies CNS damage nonlinearly when high `h_CRS_eff` and high circulating `E_CAR_c` occur simultaneously; setting `c_car_bbb_org = 0` for non-CNS organs simplifies the term cleanly to `kap_crs_org * h_CRS_eff(t)`.
- **Edge case:** When `h_CRS_eff = 0`, even a massive circulating CAR-T pool (`E_CAR_c >> K_bbb_org`) causes zero BBB-breakdown ICANS damage here because the barrier stays intact.

##### Part E — Reversible Healing vs. Irreversible Cumulative Damage (`- k_rep_org * Dmg_org`)

```text
dDmg_org / dt = (Total injury rate from Parts A–D) - k_rep_org * Dmg_org(t)
```

- **Why this term exists:** Different healthy organs recover at dramatically different speeds — the liver regenerates substantially between cycles, kidneys and peripheral nerves heal very slowly, and anthracycline heart muscle damage is largely permanent over a patient's lifetime.
- **Why this math form:** One single first-order repair rate `k_rep_org >= 0` seamlessly spans the entire spectrum:
  - *`k_rep_org = 0`:* Purely irreversible lifetime cumulative damage (`Dmg_org` only ever rises, acting like a lifetime dose/AUC cap).
  - *`k_rep_org > 0`:* Exponential recovery between treatment cycles, guaranteeing `Dmg_org(t) >= 0` strictly (since `-k_rep_org * Dmg_org -> 0` as `Dmg_org -> 0`).
- **Edge case:** A patient with pre-existing organ injury or prior chemo starts with `Dmg_org(0) > 0`, immediately tightening the remaining safe headroom below `Dmg_org_max`.

**How the parts interact:** Adding Parts A–D inside one unified `Dmg_org` state per organ captures dangerous cross-modality collisions automatically — for example, hepatotoxic chemo (Part A) plus checkpoint hepatitis (Part B) plus radiation dose to the liver (`Step 20c`) all stack against the same `Dmg_liver <= Dmg_liver_max` ceiling and simultaneously feed into Equation 15.3.

**Symbol Intuition Table (Shared Across Equation 15.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Dmg_org(t)`, `Dmg_org_max` | E | Current functional damage index of organ `org` and clinical failure ceiling (usually `1`) | Approaching `Dmg_org_max` blocks further dosing; liver/kidney ratios also slow PK clearance (Eq. 15.3) |
| `kap_org_q`, `kap_org_int_q,r` | A | Peak chemo/metabolite injury rate and 2-way organ-toxicity synergy | Higher values accelerate chemical organ damage; `0` means substance `q` spares organ `org` |
| `kap_irAE_org`, `c_ctla_org`, `c_pd1_org`, `c_dual_org` | B | Autoimmune irAE injury rate and single/dual checkpoint weights | Large `c_dual_org` penalizes simultaneous systemic anti-CTLA-4 + anti-PD-1 dosing |
| `eta_dex_irAE` | B | Corticosteroid (`dex`) suppression of autoimmune organ inflammation | Closer to `1` means steroids rapidly halt irAE progression (while also suppressing T cells in Step 18) |
| `kap_off_org`, `alpha_CAR_org`, `K_off_org` | C | CAR-T off-tumor injury rate, healthy organ antigen expression, and saturation pool | If `alpha_CAR_org = 0`, organ is completely spared from off-tumor CAR-T attack |
| `kap_crs_org`, `c_car_bbb_org`, `K_bbb_org` | D | CRS organ stress rate and CNS blood-brain barrier CAR-T amplification | Positive `c_car_bbb_org` (for `neuro`) creates severe ICANS when CRS and high `E_CAR_c` coincide |
| `k_rep_org` | E | Natural organ healing / regeneration rate (`1 / time`) | `0` gives purely irreversible cumulative injury (heart); larger values allow faster inter-cycle recovery (liver) |

---

#### Equation 15.3: Organ-to-PK Clearance Feedback (`k_elim_q(t)`)

```text
k_elim_q(t) = max( k_elim_q_min,
                   k_elim_q0 * ( 1 - psi_liver_q * (Dmg_liver(t) / Dmg_liver_max)
                                   - psi_kidney_q * (Dmg_kidney(t) / Dmg_kidney_max) ) )
```

*(with `psi_liver_q >= 0`, `psi_kidney_q >= 0`, and `psi_liver_q + psi_kidney_q <= 1`)*

**Core idea:** As liver or kidney injury rises toward organ failure, the body's ability to clear drugs processed by those organs drops proportionally — creating a realistic clinical feedback loop where overdosing slows drug removal and causes exposure and toxicity to snowball.

**Why it is shaped this way:**
- **Normalized damage fractions `Dmg_liver / Dmg_liver_max` and `Dmg_kidney / Dmg_kidney_max`:** Scaling each organ's injury by its failure ceiling makes the feedback dimensionless and independent of whatever numerical scale you pick for `Dmg_org_max`.
- **Separate hepatic (`psi_liver_q`) and renal (`psi_kidney_q`) clearance weights with `psi_liver_q + psi_kidney_q <= 1`:** Every drug has its own elimination route:
  - *Hepatically cleared drugs* (e.g., doxorubicin, paclitaxel, irinotecan): high `psi_liver_q`, low/zero `psi_kidney_q`.
  - *Renally cleared drugs* (e.g., cisplatin, carboplatin, methotrexate): high `psi_kidney_q`, low/zero `psi_liver_q`.
  - *Monoclonal antibodies & cytokines* (`anti_PD1`, `anti_CTLA4`, `toci`): cleared via cellular catabolism and FcRn recycling rather than liver enzymes or kidney filtration, so `psi_liver_q = psi_kidney_q = 0` (`k_elim_q(t) = k_elim_q0` stays unchanged).
  - The leftover fraction `1 - psi_liver_q - psi_kidney_q` represents non-hepatic, non-renal clearance (spontaneous hydrolysis, plasma esterases, protein/cellular binding).
- **Strict positive floor `max(k_elim_q_min, ...)`:** During aggressive schedule-optimization searches, a trial dose might temporarily push `Dmg_liver > Dmg_liver_max`. Clamping below at `k_elim_q_min > 0` guarantees elimination rate `k_elim_q(t)` can never hit `0` or flip negative (which would make blood drug concentration explode exponentially to infinity).
- **Quasi-static step update:** Evaluating `k_elim_q(t)` from start-of-step organ damage in Step 21 (Step 1a) keeps Step 9's central PK ODE strictly linear in `Amt_q` over `[t, t + dt]`.

**Extreme-case checks:**
- *Healthy organs (`Dmg_liver = Dmg_kidney = 0`):* `k_elim_q(t) = k_elim_q0` (baseline healthy PK clearance).
- *Renal failure (`Dmg_kidney = Dmg_kidney_max`) on a 90% renally cleared drug (`psi_kidney_q = 0.9`, `psi_liver_q = 0`):* Clearance crashes to `10%` of baseline (or `k_elim_q_min`), raising blood AUC tenfold and rapidly triggering severe bone marrow and kidney failure unless the schedule backs off.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `k_elim_q0` | Healthy baseline central elimination rate of dynamic substance `q` | Directly sets drug blood half-life (`ln(2) / k_elim_q0`) when liver and kidneys are healthy |
| `psi_liver_q`, `psi_kidney_q` | Fractions of drug `q`'s elimination handled by liver vs. kidneys (`sum <= 1`) | Larger values make drug `q`'s blood levels more vulnerable to liver/kidney injury; both `0` for antibodies |
| `Dmg_liver / Dmg_liver_max`, `Dmg_kidney / Dmg_kidney_max` | Fractional loss of liver and kidney clearance capacity | Rising toward `1` linearly reduces `k_elim_q(t)`, creating the overdose toxicity spiral |
| `k_elim_q_min` | Strict positive floor on elimination rate (`> 0`) | Prevents zero or negative clearance during extreme optimization trials |

---

### Intuition for Step 16: Cytokine Release Syndrome (CRS) and Rescue Drugs

*[<- Back to Step 16 Equations](#step-16-cytokine-release-syndrome-crs-and-rescue-drugs)*

---

#### Equation 16.1: Global CAR-T Target Engagement and Macrophage Amplification (`Eng_CAR_tot`)

**Master equation:**

```text
Eng_CAR_tot(t) = Sum over i in Set_grid_active(t) of
                 [ E_CAR_iA(t) * ( N_CAR_pos_i(t) / (K_eng * V_geom_i + N_CAR_pos_i(t)) )
                   * ( 1 + b_mac_crs * ( Mac_i(t) / (K_mac_crs * V_geom_i + Mac_i(t)) ) ) ]
```

**High-level structure:** Sum across every 3D tumor box `i` to count how many active CAR-T cells are simultaneously bound to cancer targets (Part A), then amplify each box's inflammatory output according to how many local macrophages are sitting beside them ready to dump IL-6 into the bloodstream (Part B).

##### Part A — Saturating CAR-T Target Engagement (`E_CAR_iA * N_CAR_pos_i / (K_eng * V_geom_i + N_CAR_pos_i)`)

```text
E_CAR_iA(t) * ( N_CAR_pos_i(t) / (K_eng * V_geom_i + N_CAR_pos_i(t)) )
```

- **Why this term exists:** Resting CAR-T cells floating in an empty box do not trigger a cytokine storm — CRS only ignites when active CAR-T cells (`E_CAR_iA`) physically latch onto target-expressing cancer cells (`N_CAR_pos_i`).
- **Why this math form:**
  - *Michaelis-Menten target saturation:* One CAR-T cell can only engage a finite number of tumor targets at a time. When tumor burden is dense (`N_CAR_pos_i >> K_eng * V_geom_i`), the fraction saturates cleanly toward `1` (nearly `100%` of local active CAR-T cells are engaged); when the tumor shrinks (`N_CAR_pos_i -> 0`), engagement smoothly shuts off toward `0`.
  - *Why `K_eng * V_geom_i` instead of a plain constant `K_eng`:* Dividing numerator and denominator by `V_geom_i` turns the fraction into `(N_CAR_pos_i / V_geom_i) / (K_eng + N_CAR_pos_i / V_geom_i)`, which depends purely on local target cell **density**. Splitting 1 box into 8 divides `E_CAR_iA`, `N_CAR_pos_i`, and `V_geom_i` by 8 simultaneously, leaving `Eng_CAR_tot(t)` strictly invariant across octree splits and merges.
- **Edge case:** If all clones in box `i` lose the CAR target antigen (`alpha_CAR = 0`, so `N_CAR_pos_i = 0`), engagement drops to `0` immediately even if `E_CAR_iA` is huge.

##### Part B — Macrophage-Driven IL-6 Amplification (`1 + b_mac_crs * Mac_i / (K_mac_crs * V_geom_i + Mac_i)`)

```text
1 + b_mac_crs * ( Mac_i(t) / (K_mac_crs * V_geom_i + Mac_i(t)) )
```

- **Why this term exists:** Clinically, the massive IL-6 surge driving life-threatening CRS is produced mostly by bystander macrophages and monocytes activated by IFN-gamma from engaged CAR-T cells — not by the CAR-T cells alone.
- **Why this math form:**
  - *`1 + ...` baseline multiplier:* The `1` represents the baseline cytokine signal emitted directly by engaged CAR-T cells themselves; the `+ b_mac_crs * (...)` term adds the macrophage amplification cascade on top, capped at `(1 + b_mac_crs)` when macrophage density saturates (`Mac_i / V_geom_i >> K_mac_crs`).
  - *Octree invariance via `K_mac_crs * V_geom_i`:* Again converts `Mac_i` into local macrophage density (`Mac_i / V_geom_i`), ensuring grid refinement never distorts CRS severity.
- **Edge case:** If local macrophages were heavily depleted by prior chemotherapy (`Mac_i -> 0`), the multiplier collapses cleanly to `1` (baseline CAR-T-only signal without macrophage amplification).

**How the parts interact:** Because `Eng_CAR_tot(t)` scales with both tumor burden (`N_CAR_pos_i`) and macrophage infiltration (`Mac_i`, which itself surges in Step 11.6 as dead tumor debris piles up), a large tumor hit with a single massive CAR-T bolus creates a self-reinforcing CRS spike — explaining why debulking the tumor first or splitting CAR-T doses lowers storm risk dramatically.

**Symbol Intuition Table (Shared Across Equation 16.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `E_CAR_iA(t)` | A | Active (non-exhausted) CAR-T cell count inside box `i` (Step 19) | Scales CRS engagement linearly; exhausted `E_CAR_iX` cells do not drive CRS |
| `N_CAR_pos_i(t)` | A | Target-antigen-weighted cancer cell burden in box `i` (Step 19) | Higher tumor burden saturates engagement toward `1`; `0` (clearance or antigen escape) shuts off tumor CRS |
| `K_eng` | A | Target cancer cell density (`cells / volume`) for 50% CAR-T engagement | Lower `K_eng` means CAR-T cells stay fully engaged even at sparse tumor densities |
| `Mac_i(t)` | B | Local active macrophage count inside box `i` (Step 11.6) | More macrophages amplify IL-6 storm output up to `(1 + b_mac_crs)`-fold; `0` leaves baseline `1` |
| `b_mac_crs`, `K_mac_crs` | B | Max macrophage CRS amplification factor and half-max macrophage density | Higher `b_mac_crs` makes myeloid-rich tumors far more prone to severe CRS; `0` turns off macrophage amplification |

---

#### Equation 16.2: Systemic CRS Cytokine ODE (`dC_CRS / dt`)

**Master equation:**

```text
dC_CRS(t, c) / dt = ( 1 - eta_dex_crs * h_dex(t, c) )
                  * ( sigma_CRS * Eng_CAR_tot(t)
                      + sigma_CRS_off * E_CAR_c(t) * ( Sum over org of alpha_CAR_org )
                      + sigma_CRS_IL2 * h_IL2(t, c) * E_c(t) )
                  - k_clear_CRS * C_CRS(t, c)
```

**High-level structure:** `Rate of change of blood CRS cytokines = (Part B: Corticosteroid brake) * (Part A: Combined storm production from tumor CAR-T, off-tumor CAR-T, and high-dose IL-2) - (Part C: Natural blood clearance)`.

##### Part A — Three Parallel Cytokine-Storm Production Sources

```text
sigma_CRS * Eng_CAR_tot(t)
+ sigma_CRS_off * E_CAR_c(t) * ( Sum over org of alpha_CAR_org )
+ sigma_CRS_IL2 * h_IL2(t, c) * E_c(t)
```

- **Why this term exists:** Systemic cytokine storms can ignite from three distinct clinical pathways: (1) on-tumor CAR-T engagement amplified by macrophages (`Eng_CAR_tot`), (2) circulating CAR-T cells (`E_CAR_c`) bumping into target antigens weakly expressed on healthy organs (`alpha_CAR_org`), and (3) high-dose systemic IL-2 over-stimulating endogenous T cells (`E_c`, known clinically as capillary leak / cytokine syndrome).
- **Why this math form:** Adding the three independent biological production rates linearly lets one compact systemic state `C_CRS(t, c)` capture CRS across CAR-T monotherapy, combination CAR-T + IL-2, and off-tumor cross-reactivity. Note how the second term rewards **direct intratumoral CAR-T injection** (Step 19): keeping initial circulating `E_CAR_c` low cuts off-tumor CRS production immediately.
- **Edge case:** In pure chemotherapy or checkpoint-inhibitor regimens (`E_CAR_iA = E_CAR_c = 0`, `h_IL2 = 0`), all three sources equal `0` and `C_CRS` stays at `0`.

##### Part B — Corticosteroid Suppression of Cytokine Production (`1 - eta_dex_crs * h_dex`)

```text
( 1 - eta_dex_crs * h_dex(t, c) )
```

- **Why this term exists:** Systemic corticosteroids like dexamethasone (`q = dex` in Category 1 PK) act directly on immune cells to shut down transcription and release of inflammatory cytokines (IL-6, IFN-gamma) when CRS escalates or becomes steroid-requiring.
- **Why this math form:** Because `eta_dex_crs in [0, 1]` and `h_dex(t, c) in [0, 1]`, the multiplier `(1 - eta_dex_crs * h_dex)` stays strictly in `[0, 1]`, smoothly dialing cytokine production down without ever turning production negative. Unlike tocilizumab (Equation 16.3), dexamethasone acts *upstream* on production — which lowers raw `C_CRS(t, c)` directly, at the clinical trade-off that `h_dex` also suppresses T-cell and CAR-T proliferation in Steps 18 and 19.
- **Edge case:** With no steroids (`h_dex = 0`), the factor equals `1` (unblocked production); at saturating steroid dose (`h_dex -> 1`), production drops to fraction `(1 - eta_dex_crs)`.

##### Part C — Natural Blood Cytokine Clearance (`- k_clear_CRS * C_CRS`)

```text
- k_clear_CRS * C_CRS(t, c)
```

- **Why this term exists:** Inflammatory cytokines have finite half-lives in blood plasma (hours to a day) and clear naturally once the triggering CAR-T / macrophage activation subsides or steroids turn off production.
- **Why this math form:** First-order decay `-k_clear_CRS * C_CRS` guarantees `C_CRS(t, c) >= 0` strictly and creates a realistic delay between shutting down cytokine release and seeing blood storm levels fall back to baseline.
- **Edge case:** If all sources drop to `0`, `C_CRS(t, c)` decays exponentially with half-life `ln(2) / k_clear_CRS`.

**How the parts interact:** `C_CRS(t, c)` tracks the running balance between storm ignition (Part A) and plasma clearance (Part C). If CAR-T cells expand rapidly inside a large macrophage-rich tumor, Part A overwhelms Part C and `C_CRS` climbs sharply — forcing either proactive steroid suppression (Part B, which dampens CAR-T expansion too) or downstream receptor blockade with tocilizumab (Equation 16.3).

**Symbol Intuition Table (Shared Across Equation 16.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `sigma_CRS` | A | Blood CRS cytokine release rate per engaged tumor CAR-T unit | Higher values make on-tumor CAR-T killing trigger steeper CRS spikes |
| `sigma_CRS_off`, `alpha_CAR_org` | A | Off-tumor CRS release rate and healthy-organ target expression | Non-zero values mean circulating `E_CAR_c` sparks systemic CRS even outside the tumor |
| `sigma_CRS_IL2` | A | Cytokine-storm release rate when high-dose systemic IL-2 activates `E_c` | Captures high-dose IL-2 toxicity; `0` if IL-2 is unused or non-storm-inducing |
| `eta_dex_crs`, `h_dex(t, c)` | B | Max steroid suppression of CRS production and blood steroid Hill signal | Higher values cut raw `C_CRS` generation directly (while also throttling T/CAR-T growth in Steps 18–19) |
| `k_clear_CRS` | C | Natural plasma clearance rate of CRS inflammatory cytokines (`1 / time`) | Larger values clear a storm faster once triggers stop; smaller values prolong systemic exposure |

---

#### Equation 16.3: Tocilizumab Receptor Blockade, Effective CRS Severity, and Safety Cap (`C_CRS_eff`, `h_CRS_eff`)

```text
C_CRS_eff(t, c) = C_CRS(t, c) * ( 1 - eta_toci * h_toci(t, c) )
h_CRS_eff(t)    = ( C_CRS_eff(t, c)^hill_crs ) / ( EC50_crs^hill_crs + C_CRS_eff(t, c)^hill_crs )

Safety constraint:  C_CRS_eff(t, c) <= C_CRS_max     for all t in [0, T]
```

**Core idea:** Tocilizumab (`q = toci`) does not remove cytokines from the blood — it plugs IL-6 receptors on host organs so only the unblocked fraction `C_CRS_eff` actually harms bone marrow, brain, and vital organs, allowing doctors to calm CRS without shutting down CAR-T tumor killing.

**Why it is shaped this way:**
- **Downstream multiplier `1 - eta_toci * h_toci(t, c)` on `C_CRS` (not inside `dC_CRS / dt`):** This captures a real pharmacological subtlety of tocilizumab: because it blocks IL-6 *receptors* rather than halting IL-6 *secretion*, raw blood IL-6 (`C_CRS`) stays elevated (or keeps rising) while the tissue-damaging signal felt by host organs (`C_CRS_eff`) drops immediately by up to fraction `eta_toci` — and crucially, `h_toci` never appears in Step 19's CAR-T proliferation or killing equations, preserving full anti-tumor efficacy.
- **Saturating Hill severity curve `h_CRS_eff(t) in [0, 1]`:** Converts `C_CRS_eff` into a bounded dimensionless severity index centered around `EC50_crs` with steepness `hill_crs`, which plugs directly into Step 15a (bone-marrow CRS hematotoxicity `E_crs_u * h_CRS_eff`) and Step 15b (organ stress and CNS blood-brain barrier breakdown `DmgRate_crs_org`).
- **Hard clinical safety constraint `C_CRS_eff(t, c) <= C_CRS_max`:** Gives the future treatment-schedule optimizer an explicit ceiling that governs split CAR-T dosing, IV vs. intratumoral route selection, and the exact timing of tocilizumab vs. dexamethasone rescue.

**Extreme-case checks:**
- *No tocilizumab (`h_toci = 0`):* `C_CRS_eff(t, c) = C_CRS(t, c)` (full unshielded cytokine storm hits host organs).
- *Full tocilizumab blockade (`h_toci -> 1`) with imperfect blockade (`eta_toci < 1`, e.g., non-IL-6 cytokines like IFN-gamma / IL-1 still active):* `C_CRS_eff` drops to `(1 - eta_toci) * C_CRS`. If a massive storm still pushes `(1 - eta_toci) * C_CRS > C_CRS_max`, tocilizumab alone is not enough and the model naturally requires adding dexamethasone (`h_dex` in Eq. 16.2) — matching real clinical CRS rescue protocols!

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `eta_toci`, `h_toci(t, c)` | Max IL-6R blockade efficiency (`[0, 1]`) and blood tocilizumab Hill signal | Higher values slash `C_CRS_eff` immediately without weakening CAR-T tumor kill; `< 1` leaves residual non-IL-6 storm |
| `C_CRS_eff(t, c)` | Effective tissue-damaging CRS cytokine level felt by host organs | Drives `h_CRS_eff` and is bounded by `C_CRS_max`; stays lower than raw `C_CRS` while tocilizumab is onboard |
| `EC50_crs`, `hill_crs` | Half-maximal CRS severity concentration and Hill steepness exponent | Lower `EC50_crs` means marrow/CNS toxicity activates at milder storms; higher `hill_crs` makes toxicity onset abrupt |
| `h_CRS_eff(t)` | Bounded `[0, 1]` systemic CRS severity signal | Directly drives Step 15a marrow suppression (`E_crs_u`) and Step 15b organ/ICANS damage (`kap_crs_org`) |
| `C_CRS_max` | Clinical safety ceiling on effective CRS intensity | Tighter cap forces split CAR-T dosing, intratumoral delivery, or earlier tocilizumab/steroid rescue |

---

### Intuition for Step 17: Active Drug Metabolites and Cellular Byproducts

*[<- Back to Step 17 Equations](#step-17-active-drug-metabolites-and-cellular-byproducts)*

---

#### Equation 17.1: Active and Toxic Drug Metabolites — Systemic Cascade (`MetabIn_q`) and Local Prodrug Activation (`Prod_q`)

**Master equations:**

```text
Case 1 — Systemic (hepatic/central) parent-to-metabolite cascade (q in Set_sub_dyn):
  MetabIn_q(t) = Sum over r in Set_sub_dyn of [ frac_met(r -> q) * k_elim_r(t) * Amt_r(t, c) ]
  (Constraint: Sum over q of frac_met(r -> q) <= 1; multiply by MW_q / MW_r if using mass units)

Case 2 — Local tumor-activated prodrug conversion (q in Set_sub_endo, C_homeo_q = 0):
  Prod_q(t, i) = Sum over r in Set_sub_dyn of [ frac_loc(r -> q, h_O2(t, i)) * k_act_r(i) * Amt_r(t, i) ]
  (Constraint: k_act_r(i) <= k_bind_r(i); e.g., hypoxia-activated: frac_loc = frac_max(r -> q) * (1 - h_O2(t, i)))
```

**High-level structure:** Track *only* chemically active or organ-toxic breakdown products — skipping inert waste completely — by tapping directly into the parent drug's elimination stream in blood (Part A) or its local cellular uptake stream inside tumor boxes (Part B).

##### Part A — Systemic Hepatic Parent-to-Metabolite Cascade (`MetabIn_q`)

```text
MetabIn_q(t) = Sum over r in Set_sub_dyn of [ frac_met(r -> q) * k_elim_r(t) * Amt_r(t, c) ]
```

- **Why this term exists:** Many clinical oncology drugs either do not work until the liver activates them (prodrugs like irinotecan $\to$ SN-38 or capecitabine $\to$ 5-FU) or produce long-lived toxic byproducts that injure healthy organs even after the parent drug clears (like cardiotoxic doxorubicinol or bladder-toxic acrolein). Conversely, inactive waste excreted in urine/bile never touches any hazard or organ equation, so modeling it is unnecessary — `k_elim_r(t)` already removes it.
- **Why this math form:**
  - *Tapping directly into `k_elim_r(t) * Amt_r(t, c)`:* Because `k_elim_r(t) * Amt_r(t, c)` is the exact rate at which parent drug `r` disappears from central blood `c` (Step 9), multiplying by `frac_met(r -> q) in [0, 1]` diverts that exact fraction into active metabolite `q` while keeping the Category 1 PK ODE system strictly linear over `[t, t + dt]`.
  - *Mass/molar conservation (`Sum over q of frac_met(r -> q) <= 1`):* Guarantees you never create more metabolite molecules than parent molecules eliminated; the remaining fraction `1 - Sum_q frac_met(r -> q)` is inert excretion and dropped. (In mass units rather than molar units, scaling by `MW_q / MW_r` keeps exact stoichiometry.)
  - *Organ-feedback note:* If a drug relies heavily on liver conversion alongside kidney excretion, splitting `k_elim_r(t)` into hepatic + renal + other parts lets `Dmg_liver(t)` (Step 15c) specifically reduce hepatic prodrug activation.
- **Edge case:** Protein immunotherapies (`anti_PD1`, `anti_CTLA4`, `IL2`, `toci`) break down into ordinary amino acids rather than active small-molecule metabolites, so `frac_met(r -> q) = 0` cleanly decouples them; at very high doses where liver enzymes saturate, linear conversion can be swapped for a saturable Michaelis-Menten rate.

##### Part B — Local Tumor-Activated Prodrug Conversion (`Prod_q`)

```text
Prod_q(t, i) = Sum over r in Set_sub_dyn of [ frac_loc(r -> q, h_O2(t, i)) * k_act_r(i) * Amt_r(t, i) ]
```

- **Why this term exists:** Hypoxia-activated prodrugs (like evofosfamide) and locally enzyme-activated drugs are engineered to stay harmless in healthy, well-oxygenated blood and turn cytotoxic *only* inside oxygen-starved tumor interiors (`Set_Np`) — the exact sanctuaries where standard chemotherapy and radiation struggle.
- **Why this math form:**
  - *Sub-rate constraint `k_act_r(i) <= k_bind_r(i)`:* Local activation draws from the parent drug's local cellular uptake/binding sink `k_bind_r(i)` in Step 9, ensuring a box can never activate more parent drug than it actually consumes.
  - *Oxygen-gated yield `frac_loc(r -> q, h_O2)`:* Writing `frac_loc = frac_max(r -> q) * (1 - h_O2(t, i))` turns conversion nearly off (`~0`) in normoxic well-perfused boxes (`h_O2` near `1`) and ramps it to full strength inside hypoxic `Set_Np` cores (`h_O2 -> 0`).
  - *Category 3 placement (`C_homeo_q = 0`):* Short-lived locally activated metabolites act inside their home box and nearby neighbors via Step 9's Category 3 ODE (inheriting diffusion, fluid drag, and blood washout automatically). If a locally activated metabolite survives long enough in blood to cause systemic toxicity, it simply moves to Category 1 with washout return into `c` (matching Step 10).
- **Edge case:** In well-oxygenated healthy margin boxes (`h_O2 -> 1`), a hypoxia-activated prodrug yields `Prod_q -> 0`, automatically sparing healthy tissue without needing separate spatial masks.

**How the parts interact:** Because active systemic metabolites (`Case 1`) and locally activated prodrugs (`Case 2`) live directly inside the existing substance vector `Amt_q`, they require zero new transport or PD machinery — they automatically inherit fixed-box `AV_q`, diffusion `k_diff_q`, convective drag `rf_q`, octree split/merge conservation, PD Hill hazards (Step 7), and organ toxicity (Step 15).

**Symbol Intuition Table (Shared Across Equation 17.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `frac_met(r -> q)` | A | Fraction of eliminated parent drug `r` converted centrally into metabolite `q` | Larger values generate higher systemic peak of `q` (delayed behind parent `r`); `0` for inert breakdown or protein antibodies |
| `k_elim_r(t)` | A | Organ-dependent systemic elimination rate of parent drug `r` (Step 15c) | Scales how fast parent drug `r` turns over into metabolite `q` in blood `c` |
| `MetabIn_q(t)` | A | Total systemic metabolic production rate entering `dAmt_q(t, c) / dt` (Step 9) | Acts as an internal blood infusion of `q` driven by parent drug `r`; `0` for parent drugs |
| `k_act_r(i)` | B | Local cellular activation rate constant of parent prodrug `r` in box `i` (`<= k_bind_r(i)`) | Faster local enzyme/uptake activation raises local metabolite `q`; `0` if box lacks activating cells/enzymes |
| `frac_loc(r -> q, h_O2)` | B | Oxygen-dependent conversion yield from parent `r` to active metabolite `q` | For hypoxia-activated prodrugs (`frac_max * (1 - h_O2)`), spikes in hypoxic `Set_Np` cores and drops near `0` in normoxic tissue |
| `Prod_q(t, i)` | B | Local generation rate of short-lived metabolite `q` fed into Category 3 PK | Drives localized tumor killing inside target boxes while blood washout keeps systemic levels low |

---

#### Equation 17.2: Lumped Metabolic Acidosis Field (`Prod_acid`)

```text
Prod_acid(t, i) = Sum over s in Set_live of
                  [ p_acid_s * ( 1 + g_hyp_acid_s * ( 1 - h_O2(t, i) ) ) * N_i,s(t) ]
```

*(Solved across all boxes via Step 9 Category 3 ODE with buffered arterial blood baseline `C_homeo_acid > 0`, `k_decay_acid = 0`, and `k_bind_acid(i) = 0`.)*

**Core idea:** Rather than modeling dozens of individual glycolytic metabolites separately, lump cellular acid export (lactic acid / `H+`) into one Category 3 field driven by baseline aerobic fermentation (the Warburg effect) plus an oxygen-shortage surge (the Pasteur effect), balanced against blood pH buffering.

**Why it is shaped this way:**
- **`p_acid_s * ( 1 + g_hyp_acid_s * (1 - h_O2(t, i)) )`:** The `1` inside the parentheses captures the **Warburg effect** — many cancer clones run aerobic glycolysis and export acid (`p_acid_s > 0`) even when oxygen is plentiful, whereas healthy cells have low `p_acid_s`. The `+ g_hyp_acid_s * (1 - h_O2)` term captures the **Pasteur effect** — whenever local oxygen drops (`1 - h_O2` rises toward `1`), cells switch heavily to anaerobic glycolysis and multiply acid output by up to `(1 + g_hyp_acid_s)`-fold.
- **Linear sum over `N_i,s(t)` with start-of-step `h_O2(t, i)`:** Summing linearly across cell counts makes `Prod_acid(t, i)` strictly extensive (conserved identically when boxes split or merge in Step 14), and holding `h_O2(t, i)` quasi-static at start-of-step `t` keeps Step 9's Category 3 transport ODE strictly linear in `Amt_acid`.
- **Category 3 buffering (`C_homeo_acid > 0`, `k_decay_acid = 0`, `k_bind_acid = 0`):** Protons do not spontaneously decay away (`k_decay_acid = 0`); instead, circulating blood buffers tissue pH back toward normal arterial baseline `C_homeo_acid` via `-k_vasc_acid(i) * (Amt_acid - C_homeo_acid * AV_acid)`. In well-perfused `Set_Nc`, strong blood washout keeps acidity mild; in poorly perfused hypoxic `Set_Np` cores, low `k_vasc_acid` plus high `1 - h_O2` causes severe acidosis.
- **Multi-module downstream hooks:** Through its centered Hill responses (`dh_acid`, `h_add_acid` from Step 7a), `acid` simultaneously accelerates MMP collagen digestion (`beta_deg_acid > 0` in Step 11.3), injures healthy stromal cells and neutralizes weak-base chemo drugs via 2-way interactions (Step 7b), and drives endogenous T-cell and CAR-T exhaustion (`c_acid_exh`, `c_acid_CAR` in Steps 18–19).

**Extreme-case checks:**
- *Healthy well-perfused margin (`p_acid_s` tiny, `h_O2 ~ h_ref_O2`, high `k_vasc_acid`):* `C_acid(t, i)` stays at `C_homeo_acid`, giving `dh_acid = 0` and `h_add_acid = 0` (zero fake acid toxicity or T-cell exhaustion at normal blood pH).
- *Crowded hypoxic tumor core (`h_O2 -> 0`, `k_vasc_acid ~ 0`, large `N_cancer_i`):* Acid export surges to `p_acid_s * (1 + g_hyp_acid_s) * N_i,s`, creating an acidic fortress that suppresses T cells and erodes surrounding healthy tissue at the rim.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `p_acid_s` | Baseline aerobic acid/lactate secretion rate per cell of state `s` (Warburg effect) | Higher values make clone `s` acidify even well-oxygenated tissue; low for healthy stromal cells |
| `g_hyp_acid_s` | Hypoxic glycolysis amplification factor for state `s` (Pasteur effect) | Higher values produce a sharp acid surge as `h_O2 -> 0`; `0` makes acid output independent of oxygen |
| `1 - h_O2(t, i)` | Local oxygen-shortage driver (`0` at full O2 saturation, `1` in anoxia) | Couples Category 2 oxygen depletion directly into Category 3 metabolic acidosis |
| `C_homeo_acid` | Physiological arterial blood acid/pH baseline (`> 0`) | Sets blood buffering target in Step 9 and the neutral zero-stress reference `h_ref_acid` in Step 7a |

---

#### Equation 17.3: Lumped Necrotic Lysis and Senescence SASP Field (`Prod_lysis`)

**Master equation:**

```text
Prod_lysis(t, i) = ( 1 / dt ) * Sum over s in Set_live, mode of
                     [ sigma_lysis(mode) * TrueDeath_i,s(t, mode) * cellSize_i,s(t) ]
                 + Sum over s in Set_sen of [ sigma_sasp_s * N_i,s(t) ]
```

*(Solved across all boxes via Step 9 Category 3 ODE with `C_homeo_lysis = 0` and natural enzymatic decay `k_decay_lysis > 0`.)*

**High-level structure:** `Local bystander/alarm signal production = (Part A: Acute intracellular spill from dying cells, weighted by death mode and cell size) + (Part B: Steady inflammatory broadcast from living senescent cells)`.

##### Part A — Volume- and Mode-Weighted Death Release (`(1 / dt) * Sum sigma_lysis * TrueDeath * cellSize`)

```text
( 1 / dt ) * Sum over s in Set_live, mode of
  [ sigma_lysis(mode) * TrueDeath_i,s(t, mode) * cellSize_i,s(t) ]
```

- **Why this term exists:** When cells die violently — especially by necrosis, ablation, or cytotoxic lysis — their membranes rupture and dump intracellular toxins, potassium, ATP, and alarm molecules (**DAMPs** like HMGB1) into surrounding tissue, causing bystander damage to nearby cells while calling in macrophages and T cells.
- **Why this math form:**
  - *`1 / dt` rate conversion:* `TrueDeath_i,s * cellSize_i,s` is a discrete volume of cells killed during the previous step `[t - dt, t]`. Dividing by `dt` converts that discrete burst into a continuous release rate (`amount / time`) that integrates cleanly inside Step 9's Category 3 ODE over `[t, t + dt]` (so total signal released per dead cell is independent of timestep size `dt`).
  - *Lagged `TrueDeath_i,s(t, mode)` (excluding dividing parents):* Using the most recently completed step's true death counts breaks any circular dependency between Step 21's PK ODEs (Step 1a) and Markov draws (Step 2), guarantees dividing parents never emit death toxins, and stays strictly conserved across octree splits/merges (Step 14).
  - *Multiplying by `cellSize_i,s(t)` and `sigma_lysis(mode)`:* Larger swollen cells hold more intracellular material than small cells. Setting `sigma_lysis(necrosis) >> sigma_lysis(apoptosis)` captures the sharp biological contrast between messy membrane rupture (huge DAMP/toxin spill) and neat apoptotic packaging (minimal spill).
- **Edge case:** When no cells died in the previous step (`TrueDeath_i,s = 0`), Part A equals `0` and any prior lysis cloud decays away naturally at rate `k_decay_lysis` and blood washout `k_vasc_lysis`.

##### Part B — Continuous Senescence SASP Secretion (`Sum over s in Set_sen of sigma_sasp_s * N_i,s`)

```text
Sum over s in Set_sen of [ sigma_sasp_s * N_i,s(t) ]
```

- **Why this term exists:** Senescent cells (`phase = sen`, stored in `Set_sen`) permanently stop dividing, yet they stay alive and metabolically active — continuously secreting a cocktail of inflammatory cytokines (**SASP**) that can alter drug resistance, attract immune cells, or drive chronic local inflammation long after chemotherapy stops.
- **Why this math form:** Summing `sigma_sasp_s * N_i,s(t)` directly over all live senescent states gives a steady continuous source rate (`amount / time`) that persists as long as senescent cells remain alive in box `i`, and scales extensively across octree splits and merges.
- **Edge case:** Setting `sigma_sasp_s = 0` cleanly turns off SASP secretions so `Prod_lysis` reflects purely acute cell-death spills.

**How the parts interact:** Feeding `Prod_lysis` into Step 9's Category 3 ODE with `C_homeo_lysis = 0` and `k_decay_lysis > 0` creates a localized, diffusing chemical halo around necrotic cores, post-ablation/post-radiation kill zones, and senescent pockets. Its Hill signal `h_lysis(t, i)` pulls double duty across the model: driving bystander damage and SASP-mediated resistance in Step 7, recruiting cleanup macrophages (`eta_Mac_lys`, Step 11.6), and attracting and chemotactically steering adaptive T cells and CAR-T cells (`eta_T`, `chi_T`, `eta_CAR_inf`, `chi_CAR` in Steps 18–19).

**Symbol Intuition Table (Shared Across Equation 17.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `TrueDeath_i,s(t, mode)` | A | Lagged count of state `s` cells that truly died via `mode` in `[t - dt, t]` | Drives acute lysis/DAMP spikes immediately following chemo, immune kill, ablation, or radiation |
| `cellSize_i,s(t)` | A | Pre-death physical volume of dying state `s` cells in box `i` | Swollen pre-necrotic cells release proportionally larger intracellular toxin/DAMP loads |
| `sigma_lysis(mode)` | A | Lysis/DAMP signal released per unit dead cell volume for death pathway `mode` | High for `necrosis`/`ablation_necrosis`/`immune_lysis`, low for quiet `apoptosis`; `0` silences that mode |
| `1 / dt` | A | Discrete-to-continuous step conversion factor | Keeps total signal released per dead cell strictly invariant to timestep size `dt` |
| `sigma_sasp_s` | B | Steady SASP cytokine secretion rate per live senescent cell (`s in Set_sen`) | Larger values maintain a persistent chronic inflammatory cloud even without active cell death; `0` disables SASP |
| `k_decay_lysis` | A, B | Natural enzymatic breakdown rate of spilled toxins/DAMPs/SASP in Step 9 | Controls how quickly the lysis cloud clears and how far it diffuses before fading out |

---

### Intuition for Step 18: Endogenous Adaptive Immune System (T Cells)

*[<- Back to Step 18 Equations](#step-18-endogenous-adaptive-immune-system-t-cells)*

---

#### Equation 18.1: Global Immunogenic Antigen Presentation (`Ag_tot`)

**Master equation:**

```text
Ag_tot(t) = Ag_vac_sys(t)
          + ( 1 / dt ) * Sum over i in Set_grid_active(t) of
            [ ( 1 + b_apc * ( Mac_i(t) / (K_apc * V_geom_i + Mac_i(t)) ) + b_adj * h_adj(t, i) )
              * Sum over s in Set_cancer, mode of ( alpha_imm(clone(s)) * w_imm(mode) * TrueDeath_i,s(t, mode) ) ]
```

**High-level structure:** `Global antigen priming signal = (Part A: External cancer vaccines) + (Part B: Immunogenic dead cancer cells summed across all 3D boxes, amplified locally by macrophages and intratumoral adjuvants)`.

##### Part A — External Vaccine Signal & Clone-/Mode-Weighted Tumor Death Stream

```text
Ag_vac_sys(t)
+ ( 1 / dt ) * Sum over i of [ (...) * Sum over s in Set_cancer, mode of ( alpha_imm(clone(s)) * w_imm(mode) * TrueDeath_i,s(t, mode) ) ]
```

- **Why this term exists:** Adaptive T cells in lymph nodes cannot learn to hunt a tumor just because live cancer cells exist quietly inside a mass — they prime when dying cancer cells shed recognizable antigens (or when a systemic mRNA/peptide vaccine `Ag_vac_sys` delivers those antigens directly).
- **Why this math form:**
  - *Restricted to `Set_cancer` with `TrueDeath_i,s(t, mode)` (lagged from `[t - dt, t]`):* Excludes resident healthy cells (self-tolerance) and dividing parent cells, while using the previous step's realized deaths breaks any circular loop between Step 21's immune ODEs (Step 1b) and Markov draws (Step 2). Dividing by `dt` converts discrete death counts into a step-size-invariant rate (`antigen-cells / time`).
  - *Double weighting `alpha_imm(clone(s)) * w_imm(mode)`:* Captures two independent biological gates. First, a clone's visibility `alpha_imm` governs how foreign its antigens look (clones mutating toward `alpha_imm -> 0` hide from priming). Second, death pathway weight `w_imm(mode)` is high for violent/immunogenic deaths (`necrosis`, `ablation_necrosis`, `rad_death`, `immune_lysis`) and low for quiet `apoptosis` — directly linking ablation, radiation, and CAR-T killing to systemic **abscopal / epitope-spreading** T-cell priming.
- **Edge case:** If all tumor cells die quietly (`w_imm(apoptosis) ~ 0`) or lose antigenicity (`alpha_imm = 0`), tumor-driven priming drops near `0` unless an external vaccine (`Ag_vac_sys > 0`) supplies priming independently.

##### Part B — Scale-Invariant Macrophage APC and Adjuvant Multiplier

```text
( 1 + b_apc * ( Mac_i(t) / (K_apc * V_geom_i + Mac_i(t)) ) + b_adj * h_adj(t, i) )
```

- **Why this term exists:** Dead tumor debris primes T cells far more strongly when local macrophages / antigen-presenting cells (`Mac_i`) gobble up the debris and carry it to lymph nodes, or when an intratumoral vaccine adjuvant (`q = adj`) fires up local innate cross-presentation.
- **Why this math form:**
  - *`1 + ...` structure:* The `1` represents baseline antigen drainage via tissue lymphatics and resident dendritic cells even when macrophages are scarce; macrophage assistance saturates cleanly at `+ b_apc`, and adjuvant activation adds up to `+ b_adj`.
  - *`K_apc * V_geom_i` in the denominator:* Dividing top and bottom by `V_geom_i` makes the macrophage boost a pure function of local macrophage **density** (`Mac_i / V_geom_i`). Splitting 1 box into 8 divides `Mac_i`, `V_geom_i`, and `TrueDeath_i,s` by 8 together, leaving `Ag_tot(t)` strictly invariant under octree splits and merges.
- **Edge case:** Heavy myelosuppressive chemo that depletes `Mac_i` (Step 11.6) strips away the `b_apc` boost, naturally modeling how toxic chemo weakens immune priming even while killing tumor cells.

**How the parts interact:** `Ag_tot(t)` acts as the bridge from 3D spatial killing (chemo, radiation, cryoablation, or CAR-T) up to systemic immune memory: violent local killing inside macrophage-rich boxes floods `Ag_tot(t)`, expanding the central hunter pool `E_c(t)` in Equation 18.2 to hunt down surviving clones across the entire tumor.

**Symbol Intuition Table (Shared Across Equation 18.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Ag_vac_sys(t)` | A | External systemic cancer vaccine antigen signal | Primes `E_c(t)` even without tumor cell death; `0` when no vaccine is given |
| `alpha_imm(clone(s))` | A | Antigenicity / immune visibility of cancer clone `clone(s)` | Higher values make clone `s` strongly immunogenic; `0` hides clone `s` from priming and T-cell kill |
| `w_imm(mode)` | A | Immunogenicity weight of death pathway `mode` | High for necrosis/ablation/radiation/immune lysis; low for quiet apoptosis |
| `b_apc`, `K_apc` | B | Max macrophage cross-presentation fold-boost and half-max macrophage density | Higher `b_apc` makes macrophage presence critical for priming; `0` decouples macrophages from `Ag_tot` |
| `b_adj`, `h_adj(t, i)` | B | Intratumoral adjuvant boost and local adjuvant Hill signal | Amplifies local tumor-death priming right inside an injected depot; `0` without adjuvant |

---

#### Equation 18.2: Systemic Adaptive T-Cell Pool (`dE_c / dt`)

**Master equations:**

```text
L_total_c(t)     = E_c(t) + E_CAR_c(t) + E_CAR_mem(t)
f_niche(t)       = max( 0, 1 - L_total_c(t) / L_niche_max )

rho_prime_eff(t) = rho_prime_0 * ( 1 + g_CTLA4 * h_CTLA4(t, c) + g_IL2_c * h_IL2(t, c) )
                 * ( 1 - eta_dex_T * h_dex(t, c) )

d_E_chemo(C_vec(t, comp)) = max( 0,
    Sum over q in Set_sub_dyn of [ Add_E_q * h_E_q(t, comp) ]
  + Sum over q < r in Set_sub_dyn of [ Add_E_int_q,r * h_E_q(t, comp) * h_E_r(t, comp) ] )

dE_c / dt = s_E * ( W_marrow(t) / W_marrow0 )
          + rho_prime_eff(t) * E_c(t) * ( Ag_tot(t) / (K_ag + Ag_tot(t)) ) * f_niche(t)
          - ( d_E0 + d_E_chemo(C_vec(t, c)) ) * E_c(t)
          - Sum over i in Set_grid_active(t) of Influx_T_i(t)
          + Sum over i in Set_grid_active(t) of Efflux_T_i(t)
```

**High-level structure:** `Rate of change of circulating tumor-reactive T cells = (Part A: Bone-marrow replenishment) + (Part B: Antigen-driven clonal expansion capped by shared lymphoid space) - (Part C: Natural turnover and chemo lymphodepletion) + (Part D: Exact blood-to-tumor trafficking balance)`.

##### Part A — Marrow-Coupled Replenishment and Shared Lymphoid Niche (`f_niche`)

```text
s_E * ( W_marrow(t) / W_marrow0 )
L_total_c(t) = E_c(t) + E_CAR_c(t) + E_CAR_mem(t)
f_niche(t)   = max( 0, 1 - L_total_c(t) / L_niche_max )
```

- **Why this term exists:** The body continuously generates fresh naive/reactive T cells from marrow and lymphoid organs (`s_E`), but all circulating T cells — both natural (`E_c`) and engineered CAR-T (`E_CAR_c`, `E_CAR_mem`) — compete for the same limited pool of homeostatic survival cytokines (IL-7 and IL-15), modeled by `L_niche_max`.
- **Why this math form:**
  - *Marrow scaling `W_marrow(t) / W_marrow0`:* Links Step 15a's Friberg myelosuppression directly to immune recovery — when heavy chemo crashes bone marrow, baseline T-cell replacement slows proportionally.
  - *Shared logistic cap `f_niche(t) = max(0, 1 - L_total_c / L_niche_max)`:* Prevents runaway exponential T-cell growth when `Ag_tot` is huge, and automatically creates the exact clinical rationale for **pre-CAR-T lymphodepletion**: depleting `E_c` drops `L_total_c`, pushing `f_niche` close to `1` so infused CAR-T cells in Step 19b expand dramatically. When no CAR-T is given (`E_CAR_c = E_CAR_mem = 0`), `f_niche` collapses cleanly to `max(0, 1 - E_c / L_niche_max)`.
- **Edge case:** If a large IV CAR-T bolus temporarily pushes `L_total_c > L_niche_max`, `max(0, ...)` clamps `f_niche = 0` cleanly so expansion pauses instead of turning negative.

##### Part B — Immunotherapy-Modulated Antigen Priming (`rho_prime_eff`)

```text
rho_prime_eff(t) = rho_prime_0 * ( 1 + g_CTLA4 * h_CTLA4(t, c) + g_IL2_c * h_IL2(t, c) )
                 * ( 1 - eta_dex_T * h_dex(t, c) )
+ rho_prime_eff(t) * E_c(t) * ( Ag_tot(t) / (K_ag + Ag_tot(t)) ) * f_niche(t)
```

- **Why this term exists:** Anti-CTLA-4 removes the early lymph-node priming brake (`g_CTLA4`), systemic IL-2 fuels T-cell proliferation (`g_IL2_c`), and rescue corticosteroids (`dex`, used for irAEs or CRS) suppress T-cell expansion (`eta_dex_T`).
- **Why this math form:** Separating the immune enhancers `(1 + g_CTLA4 * h_CTLA4 + g_IL2_c * h_IL2)` from the steroid brake `(1 - eta_dex_T * h_dex)` keeps priming non-negative while letting steroids suppress both baseline and immunotherapy-boosted expansion. Multiplying by `Ag_tot / (K_ag + Ag_tot)` guarantees T-cell division saturates smoothly even after massive tumor lysis (e.g., cryoablation) and shuts off cleanly when no antigen is present (`Ag_tot = 0`).
- **Edge case:** With zero drugs (`h_CTLA4 = h_IL2 = h_dex = 0`), `rho_prime_eff = rho_prime_0` (natural baseline priming rate).

##### Part C — Turnover, Chemo Lymphodepletion, and Tumor Trafficking Conservation

```text
- ( d_E0 + d_E_chemo(C_vec(t, c)) ) * E_c(t)
- Sum over i in Set_grid_active(t) of Influx_T_i(t)
+ Sum over i in Set_grid_active(t) of Efflux_T_i(t)
```

- **Why this term exists:** Cytotoxic chemotherapy kills dividing and circulating lymphocytes (`d_E_chemo`), and every T cell entering a tumor box (`Influx_T_i`) leaves the blood while every T cell exiting (`Efflux_T_i`) returns to the blood.
- **Why this math form:** Writing `- (d_E0 + d_E_chemo) * E_c` guarantees `E_c >= 0` strictly and includes optional 2-way chemo synergy/antagonism (`max(0, ...)`). Including `- Sum Influx_T_i + Sum Efflux_T_i` conserves total T-cell count strictly between blood and 3D tissue (though when the tumor is tiny compared to the whole-body lymphoid pool, dropping those two sums gives the standard large-reservoir simplification).
- **Edge case:** In healthy drug-free, tumor-free homeostasis (`Ag_tot = 0`, `Influx = Efflux = 0`, `W_marrow = W_marrow0`, `d_E_chemo = 0`), `E_c` settles cleanly to baseline steady state `E_c0 = s_E / d_E0`.

**How the parts interact:** `dE_c / dt` captures the central clinical balancing act of chemo-immunotherapy: chemotherapy generates tumor antigens (`Ag_tot`) that *fuel* Part B, yet simultaneously depletes `E_c` via `d_E_chemo` and slows `s_E` via `W_marrow` — meaning drug timing and dose dictate whether chemo helps or sabotages the patient's immune response.

**Symbol Intuition Table (Shared Across Equation 18.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `s_E`, `W_marrow / W_marrow0` | A | Baseline naive T-cell production and normalized marrow health (Step 15a) | Sets steady-state `E_c0 = s_E / d_E0`; drops during chemo-induced myelosuppression |
| `L_niche_max`, `f_niche(t)` | A, B | Shared systemic lymphoid carrying capacity (`E_c + E_CAR_c + E_CAR_mem`) | Lowering `E_c` via lymphodepletion pushes `f_niche -> 1`, boosting CAR-T/T-cell expansion |
| `rho_prime_0`, `K_ag` | B | Baseline antigen-driven T-cell expansion rate and half-max antigen signal | Higher `rho_prime_0` or lower `K_ag` produces a faster, stronger systemic T-cell surge after tumor death |
| `g_CTLA4`, `g_IL2_c` | B | Systemic anti-CTLA-4 and IL-2 priming expansion boosts | Directly amplify `rho_prime_eff` (while also driving systemic irAEs/CRS in Steps 15b, 16) |
| `eta_dex_T` | B | Corticosteroid (`dex`) suppression of T-cell proliferation (`[0, 1]`) | Captures the clinical trade-off of giving steroids for irAEs/CRS (calms toxicity, slows T-cell growth) |
| `d_E0`, `d_E_chemo` | C | Natural T-cell turnover rate and chemo-induced lymphodepletion rate | Higher `d_E_chemo` depletes `E_c` during chemo cycles (can open `f_niche` before CAR-T, or hurt concurrent ICI) |

---

#### Equation 18.3: Local Blood-to-Box Trafficking and Neighbor Chemotaxis (`Influx_T_i`, `Efflux_T_i`, `T_nbr_flux`)

**Master equations:**

```text
Blood-to-tissue entry and return:
  Influx_T_i(t) = k_inf_i * V_geom_i * exp( -c_ecm_T * phi_ecm_i(t) ) * ( 1 + eta_T * h_lysis(t, i) ) * E_c(t)
  Efflux_T_i(t) = k_eff_i * E_iA(t)

Optional conservative neighbor-to-neighbor T-cell crawling & chemotaxis:
  J_TA_i_to_j(t)   = D_T * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) )
                   * exp( chi_T * ( h_lysis(t, j) - h_lysis(t, i) ) ) * ( E_iA(t) / V_geom_i )
  J_TX_i_to_j(t)   = D_TX * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) ) * ( E_iX(t) / V_geom_i )

  T_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_TA_j_to_i(t) - J_TA_i_to_j(t) )
  T_nbr_flux_iX(t) = Sum over j in Nbr_i(t) of ( J_TX_j_to_i(t) - J_TX_i_to_j(t) )
```

**High-level structure:** T cells enter each 3D box from blood vessels blocked by thick collagen and lured in by lysis alarms (Part A), and can also crawl between adjacent boxes toward neighboring lysis hotspots while strictly conserving cell counts across every shared face (Part B).

##### Part A — Perfusion-, ECM-, and Chemokine-Gated Blood Infiltration (`Influx_T_i`, `Efflux_T_i`)

```text
Influx_T_i(t) = k_inf_i * V_geom_i * exp( -c_ecm_T * phi_ecm_i(t) ) * ( 1 + eta_T * h_lysis(t, i) ) * E_c(t)
Efflux_T_i(t) = k_eff_i * E_iA(t)
```

- **Why this term exists:** Even when a patient has millions of tumor-reactive T cells in their blood (`E_c`), solid tumors often stay "immune-excluded" because dense collagen stroma wraps around the tumor and blocks T cells from crossing out of blood vessels, whereas inflammatory DAMP/lysis signals (`h_lysis`) activate vessel walls and pull T cells inside.
- **Why this math form:**
  - *`k_inf_i * V_geom_i` (intensive perfusion rate times box volume):* High in well-perfused `Set_Nc`, near `0` in hypoxic `Set_Np`. Scaling by `V_geom_i` keeps infiltration per unit volume strictly invariant when boxes split or merge in Step 14.
  - *`exp(-c_ecm_T * phi_ecm_i)`:* Exponentially suppresses T-cell entry in dense fibrotic stroma while staying strictly positive; when MMP enzymes digest collagen (Step 11.3), `phi_ecm_i` drops and T-cell entry opens up.
  - *`1 + eta_T * h_lysis(t, i)`:* Baseline immune patrol (`1`) gets boosted up to `(1 + eta_T)`-fold when dying tumor cells or senescent SASP cells emit `h_lysis` alarms (Step 17c).
- **Edge case:** Setting `k_eff_i = 0` models complete local T-cell retention once extravasated; inside an avascular necrotic core (`k_inf_i = 0`), T cells can only arrive by crawling in from well-perfused rim neighbors via Part B.

##### Part B — Conservative Finite-Volume Inter-Box T-Cell Migration (`J_TA_i_to_j`, `T_nbr_flux`)

```text
J_TA_i_to_j(t)   = D_T * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) )
                 * exp( chi_T * ( h_lysis(t, j) - h_lysis(t, i) ) ) * ( E_iA(t) / V_geom_i )
T_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_TA_j_to_i(t) - J_TA_i_to_j(t) )
```

- **Why this term exists:** Because poorly perfused interior boxes (`Set_Np`) have almost no direct vascular entry (`k_inf_i ~ 0`), active T cells that exit blood vessels at the outer tumor rim (`Set_Nc`) must crawl inward across box faces to reach hypoxic interior cancer cells.
- **Why this math form:**
  - *Density-driven finite-volume flux `(Area_ij / d_ij) * (E_iA / V_geom_i)`:* Using concentration `E_iA / V_geom_i` ensures that when two unequal-sized octree boxes sit at equal T-cell density (`E_iA / V_geom_i = E_jA / V_geom_j`) with flat `h_lysis`, forward and reverse fluxes cancel identically (`J_TA_i_to_j = J_TA_j_to_i`).
  - *Upwind non-negativity & face conservation:* Because `J_TA_i_to_j >= 0` depends strictly on source box `i`'s density (`E_iA / V_geom_i`), box `i` can never be driven negative, and subtracting `J_TA_i_to_j` from `i` while adding the exact same term to `j` conserves total T-cell count across the entire 3D grid identically.
  - *Active vs. exhausted motility:* Exhausted T cells (`E_iX`) use slower undirected diffusion (`D_TX <= D_T`, no chemotaxis `chi_T`), reflecting their sluggish, dysfunctional state.
- **Edge case:** Setting `D_T = D_TX = 0` disables inter-box T-cell crawling cleanly if blood infiltration dominates.

**How the parts interact:** Parts A and B naturally reproduce all three classical tumor immune phenotypes: **immune-desert** (low `E_c` or `Ag_tot`), **immune-excluded** (high `E_c`, but high `c_ecm_T * phi_ecm_i` traps T cells at the rim), and **immune-inflamed** (low ECM + high `h_lysis` draws T cells deep into the tumor).

**Symbol Intuition Table (Shared Across Equation 18.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `k_inf_i`, `k_eff_i` | A | Vascular T-cell extravasation rate per volume and local exit rate back to blood | High `k_inf_i` in `Set_Nc`, near `0` in `Set_Np`; `k_eff_i = 0` locks infiltrated T cells in tissue |
| `c_ecm_T` | A, B | Physical collagen/ECM barrier strength blocking T-cell entry and crawling | High values create an "immune-excluded" tumor rim; `0` lets T cells pass freely through ECM |
| `eta_T`, `chi_T` | A, B | Lysis/DAMP vascular recruitment boost and inter-box chemotactic steering | Pulls T cells selectively toward dying/necrotic tumor zones; `0` gives undirected baseline entry/diffusion |
| `D_T`, `D_TX` | B | Tissue crawling diffusivities of active (`E_iA`) and exhausted (`E_iX`) T cells | Higher `D_T` lets rim-infiltrating T cells penetrate deeper into poorly perfused `Set_Np` cores |

---

#### Equation 18.4: Local T-Cell Exhaustion, Reinvigoration, IL-2 Expansion, and Voxel ODEs (`mu_exh_i`, `mu_rec_i`, `Prolif_T_i`, `dE_iA / dt`, `dE_iX / dt`)

**Master equations:**

```text
phi_evade_i(t) = [ Sum over clone in Set_clones of ( p_evade(clone) * N_i,clone(t) ) ]
                 / ( N_cancer_i(t) + eps_T * V_geom_i )

mu_exh_i(t)    = ( mu_exh_0 + mu_tumor_exh * phi_evade_i(t)
                   * ( 1 - eta_PD1 * h_PD1(t, i) ) * ( 1 - eta_CTLA4_loc * h_CTLA4(t, i) ) )
               * ( 1 + c_hyp_exh * ( 1 - h_O2(t, i) ) + c_acid_exh * h_add_acid(t, i) )

mu_rec_i(t)    = mu_rec_0 * ( 1 + g_rec_PD1 * h_PD1(t, i) + g_rec_IL2 * h_IL2(t, i) )

Prolif_T_i(t)  = rho_T_loc * h_IL2(t, i) * phi_crowd_imm_i(t) * ( 1 - eta_dex_T * h_dex(t, i) ) * E_iA(t)

dE_iA / dt = Influx_T_i(t) - Efflux_T_i(t) + Prolif_T_i(t)
           - mu_exh_i(t) * E_iA(t) + mu_rec_i(t) * E_iX(t)
           - ( d_E_loc0 + d_E_chemo(C_vec_i(t)) ) * E_iA(t)
           + T_nbr_flux_iA(t)

dE_iX / dt = mu_exh_i(t) * E_iA(t) - mu_rec_i(t) * E_iX(t)
           - ( d_EX_loc0 + d_E_chemo(C_vec_i(t)) ) * E_iX(t)
           + T_nbr_flux_iX(t)
```

**High-level structure:** Inside every 3D box, active hunter T cells (`E_iA`) fight a local tug-of-war: tumor checkpoints, hypoxia, and metabolic acid push them into a tired exhausted pool (`E_iX`, Part A), while checkpoint inhibitors and local IL-2 revive exhausted cells and expand active fighters (Part B), all balanced inside two coupled non-negative voxel ODEs (Part C).

##### Part A — Tumor Checkpoint Evasion & Metabolic Exhaustion (`phi_evade_i`, `mu_exh_i`)

```text
phi_evade_i(t) = [ Sum over clone in Set_clones of ( p_evade(clone) * N_i,clone(t) ) ]
                 / ( N_cancer_i(t) + eps_T * V_geom_i )

mu_exh_i(t)    = ( mu_exh_0 + mu_tumor_exh * phi_evade_i(t)
                   * ( 1 - eta_PD1 * h_PD1(t, i) ) * ( 1 - eta_CTLA4_loc * h_CTLA4(t, i) ) )
               * ( 1 + c_hyp_exh * ( 1 - h_O2(t, i) ) + c_acid_exh * h_add_acid(t, i) )
```

- **Why this term exists:** In real solid tumors, T cells frequently sit right next to cancer cells and still fail to kill them because (1) cancer clones express PD-L1 and recruit suppressive Tregs (`phi_evade_i`), and (2) oxygen-starved acidic cores metabolically burn out T cells.
- **Why this math form:**
  - *Scale-invariant clone-weighted evasion `phi_evade_i in [0, 1]`:* Averages each clone's checkpoint strength `p_evade(clone)` across the live cancer mix in box `i`, with scale-invariant density floor `eps_T * V_geom_i` preventing `0 / 0` in empty boxes while keeping `phi_evade_i` invariant under octree splits and merges.
  - *Multiplicative checkpoint blockade `(1 - eta_PD1 * h_PD1) * (1 - eta_CTLA4_loc * h_CTLA4)`:* Local anti-PD-1 blocks PD-L1 exhaustion while local anti-CTLA-4 relieves intratumoral Treg suppression (especially potent under direct intratumoral injection in Step 10); multiplying both factors keeps tumor-driven exhaustion strictly non-negative.
  - *Metabolic stress multiplier `(1 + c_hyp_exh * (1 - h_O2) + c_acid_exh * h_add_acid)`:* Hypoxia and excess acidosis multiply *both* baseline and tumor-driven exhaustion — crucially using centered `h_add_acid = max(0, h_acid - h_ref_acid)` from Step 7a so normal arterial pH produces zero artificial T-cell exhaustion.
- **Edge case:** Even with `100%` PD-1 blockade (`eta_PD1 * h_PD1 = 1`), a deeply hypoxic, acidic core (`1 - h_O2 -> 1`, `h_add_acid -> 1`) still drives elevated `mu_exh_0 * (1 + c_hyp_exh + c_acid_exh)` — explaining why checkpoint drugs alone often fail in hypoxic solid cores.

##### Part B — Reinvigoration (`mu_rec_i`) and Local IL-2 Proliferation (`Prolif_T_i`)

```text
mu_rec_i(t)   = mu_rec_0 * ( 1 + g_rec_PD1 * h_PD1(t, i) + g_rec_IL2 * h_IL2(t, i) )
Prolif_T_i(t) = rho_T_loc * h_IL2(t, i) * phi_crowd_imm_i(t) * ( 1 - eta_dex_T * h_dex(t, i) ) * E_iA(t)
```

- **Why this term exists:** Anti-PD-1 and IL-2 do not just prevent *new* exhaustion — they partially wake up already-exhausted T cells (`E_iX -> E_iA`), and local IL-2 (especially injected intratumorally) stimulates active T cells to divide right inside the tumor.
- **Why this math form:** Scaling `mu_rec_0` by `(1 + g_rec_PD1 * h_PD1 + g_rec_IL2 * h_IL2)` keeps recovery strictly non-negative and lets both agents synergize cleanly. Multiplying `Prolif_T_i` by Step 12's crowding throttle `phi_crowd_imm_i(t)` prevents dividing T cells from infinitely overstuffing a box, while `(1 - eta_dex_T * h_dex)` models local steroid suppression.
- **Edge case:** Without local IL-2 (`h_IL2 = 0`), `Prolif_T_i = 0` (local proliferation relies purely on systemic priming `E_c` + infiltration); if `mu_rec_0 = 0`, exhaustion becomes strictly irreversible.

##### Part C — Coupled Active (`E_iA`) and Exhausted (`E_iX`) Voxel ODEs

```text
dE_iA / dt = Influx_T_i - Efflux_T_i + Prolif_T_i - mu_exh_i * E_iA + mu_rec_i * E_iX - (d_E_loc0 + d_E_chemo) * E_iA + T_nbr_flux_iA
dE_iX / dt = mu_exh_i * E_iA - mu_rec_i * E_iX - (d_EX_loc0 + d_E_chemo) * E_iX + T_nbr_flux_iX
```

- **Why this term exists:** Keeping `E_iA` and `E_iX` as two separate pools lets exhausted T cells physically remain inside the tumor (still taking up space in `VolCell_i`, Step 11.1) without killing cancer cells, while remaining available as a reserve that anti-PD-1 can rapidly wake back up.
- **Why this math form:** Every exhaustion loss `-mu_exh_i * E_iA` enters `dE_iX / dt` identically as `+mu_exh_i * E_iA` (and vice versa for `mu_rec_i * E_iX`), strictly conserving local T cells during state switching. Both pools suffer local chemotherapy killing `d_E_chemo(C_vec_i(t))`, which is evaluated at *local* box concentrations (so poorly perfused cores spare local T cells slightly more than well-perfused rims).
- **Edge case:** Because every negative term in `dE_iA / dt` multiplies `E_iA` (and every negative term in `dE_iX / dt` multiplies `E_iX`), both pools stay strictly `>= 0` for all time.

**How the parts interact:** In an untreated tumor, T cells enter `E_iA`, quickly burn out via `mu_exh_i` into `E_iX`, and sit helplessly while the tumor grows. Delivering anti-PD-1 hits this switch from *both* sides simultaneously — slashing `mu_exh_i` while boosting `mu_rec_i` — converting dormant `E_iX` back into active killers `E_iA` right inside the tumor.

**Symbol Intuition Table (Shared Across Equation 18.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `p_evade(clone)`, `phi_evade_i` | A | Clone checkpoint strength (`[0, 1]`) and cancer-weighted box average | Higher values accelerate T-cell exhaustion and shield cancer from killing (Eq. 18.5); `0` removes checkpoint evasion |
| `eps_T` | A | Tiny scale-invariant cell-density floor (`cells / volume`) | Prevents `0 / 0` when `N_cancer_i = 0` while keeping `phi_evade_i` invariant under octree splits/merges |
| `mu_exh_0`, `mu_tumor_exh` | A | Baseline tissue exhaustion rate and max checkpoint-driven exhaustion rate | Higher values drain `E_iA` into `E_iX` faster, shutting down local tumor killing |
| `eta_PD1`, `eta_CTLA4_loc` | A | Local checkpoint blockade efficiencies (`[0, 1]`) relieving tumor exhaustion | Closer to `1` means anti-PD-1 / local anti-CTLA-4 strongly prevent checkpoint burnout |
| `c_hyp_exh`, `c_acid_exh` | A | Exhaustion multipliers from hypoxia (`1 - h_O2`) and excess acidity (`h_add_acid`) | Larger values make hypoxic/acidic `Set_Np` cores hostile immune sanctuaries even during anti-PD-1 therapy |
| `mu_rec_0`, `g_rec_PD1`, `g_rec_IL2` | B | Natural exhaustion recovery rate and anti-PD-1 / IL-2 reinvigoration boosts | Higher values rapidly convert dormant `E_iX` back into active killers `E_iA` |
| `rho_T_loc`, `phi_crowd_imm_i` | B | Local IL-2-driven T-cell division rate and mechanical crowding throttle (Step 12) | Enables strong local T-cell burst under intratumoral IL-2 without overstuffing box `i` |

---

#### Equation 18.5: Ratio-Dependent Endogenous T-Cell Killing Hazard (`r_imm_i`, `h_imm`, `haz_death_Tcell_i`)

```text
r_imm_i(t) = E_iA(t) / ( N_cancer_i(t) + eps_T * V_geom_i )
h_imm(t, i) = ( r_imm_i(t)^p_imm ) / ( r_imm_i(t)^p_imm + r50_imm^p_imm )

haz_death_Tcell_i(s, t) = A_imm * alpha_imm(clone(s))
                        * ( 1 - b_evade * p_evade(clone(s)) * ( 1 - eta_PD1 * h_PD1(t, i) ) )
                        * h_imm(t, i)
```

**Core idea:** One T cell cannot simultaneously kill a thousand cancer cells at full speed — killing depends on the local **effector-to-target ratio** (`r_imm_i`), then scales per cancer clone by how visible that clone is (`alpha_imm`) and how strongly its checkpoints shield it (`p_evade`), before adding straight into Step 7's Stage 1 death hazard.

**Why it is shaped this way:**
- **Effector-to-target ratio `r_imm_i = E_iA / (N_cancer_i + eps_T * V_geom_i)` (not raw `E_iA`):** If you used raw `E_iA` (mass action), `100` T cells would kill a single cancer cell and `1,000,000` cancer cells at the same per-cell hazard rate — implying each T cell could kill thousands of cells per hour. Dividing by `N_cancer_i` captures **handling-time saturation** (killer cells get swamped by huge tumor loads and become much more lethal per cancer cell as the tumor shrinks — a key reason debulking chemo/surgery/radiation helps immunotherapy finish off residual disease). Using `eps_T * V_geom_i` keeps `r_imm_i` strictly finite and **octree scale-invariant**.
- **Saturating Hill kill curve `h_imm(t, i) in [0, 1]`:** Even when T cells vastly outnumber cancer cells (`r_imm_i >> r50_imm`), cytotoxic lysis takes finite physical contact time, so killing hazard caps smoothly at `A_imm` rather than exploding to infinity.
- **Clone-specific visibility `alpha_imm` and anti-PD-1-releasable shield `(1 - b_evade * p_evade * (1 - eta_PD1 * h_PD1))`:**
  - *Self-tolerance:* Setting `alpha_imm = 0` for all resident healthy states `Set_healthy` guarantees `haz_death_Tcell_i = 0` on normal margin cells automatically.
  - *Immunoediting:* Inside the exact same box sharing the exact same `h_imm(t, i)`, highly antigenic low-evasion clones die rapidly while clones that mutate to lower `alpha_imm` or higher `p_evade` survive and take over.
  - *Direct PD-1 disinhibition:* Even before anti-PD-1 revives exhausted `E_iX` cells, `1 - eta_PD1 * h_PD1` immediately strips away the `p_evade` killing shield on already-active `E_iA` cells.

**Extreme-case checks:**
- *No active T cells (`E_iA = 0`):* `r_imm_i = 0 -> h_imm = 0 -> haz_death_Tcell_i = 0`, and by Step 7e's death-mode coupling, `Prob2_i(immune_lysis | s, death) = 0` strictly.
- *Huge tumor overload (`N_cancer_i >> E_iA / r50_imm`):* `r_imm_i << r50_imm`, so `h_imm -> 0` — T cells are numerically overwhelmed until chemo, radiation, or surgery debulks `N_cancer_i`.
- *Minimal residual disease (`N_cancer_i` tiny, `E_iA` strong):* `r_imm_i >> r50_imm`, pushing `h_imm -> 1` so surviving antigen-positive cancer cells face peak killing rate `A_imm * alpha_imm`.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `r_imm_i(t)` | Local active T-cell to cancer-cell ratio (`E_iA / (N_cancer_i + eps_T * V_geom_i)`) | Rises as `E_iA` grows OR as therapy debulks `N_cancer_i`; strictly invariant under octree splits/merges |
| `r50_imm`, `p_imm` | Effector-to-target ratio for 50% max killing speed, and Hill steepness | Smaller `r50_imm` means fewer T cells per cancer cell are needed for strong killing; higher `p_imm` creates a sharper threshold |
| `A_imm` | Maximum per-cell immune killing hazard rate (`1 / time`) | Directly scales peak killing speed when T cells outnumber targets; `0` turns off endogenous T-cell killing |
| `alpha_imm(clone(s))` | Clone antigenicity / visibility to endogenous T cells | Higher values increase selective killing of clone `s`; `0` for `Set_healthy` (self-tolerance) and antigen-loss escape clones |
| `b_evade`, `p_evade(clone(s))` | Maximum shield strength (`[0, 1]`) and clone checkpoint expression | Shields cancer cells from killing even when `E_iA` is active — until local anti-PD-1 (`eta_PD1 * h_PD1`) removes the shield |

---

### Intuition for Step 19: Engineered CAR-T Cells

*[<- Back to Step 19 Equations](#step-19-engineered-car-t-cells)*

---

#### Equation 19.1: Clonal CAR Target Burden, Antigen Escape, and Split IV vs. Intratumoral Delivery

**Master equations:**

```text
Dual-target / tandem CAR-T antigen expression (optional):
  alpha_CAR = 1 - ( 1 - alpha_CAR1 ) * ( 1 - alpha_CAR2 )

Local and global CAR-target cancer burden:
  N_CAR_pos_i(t) = Sum over s in Set_cancer of [ alpha_CAR(clone(s)) * N_i,s(t) ]
  Ag_CAR_tot(t)  = Sum over i in Set_grid_active(t) of N_CAR_pos_i(t)

Split delivery (IV infusion + direct intratumoral injection, with w_CAR_i >= 0, Sum over i of w_CAR_i = 1):
  R_CAR(t)       = R_CAR_sys(t) + Sum over i in Set_grid_active(t) of R_CAR_inj(t, i)
  R_CAR_inj(t,i) = w_CAR_i * R_CAR_loc(t)

Instantaneous boluses at time t0:
  IV bolus:            E_CAR_c(t0+)  = E_CAR_c(t0-)  + Dose_CAR_sys
  Intratumoral bolus:  E_CAR_iA(t0+) = E_CAR_iA(t0-) + w_CAR_i * Dose_CAR_loc
```

**High-level structure:** Measure how much recognizable CAR target sits inside each box and across the whole tumor (Part A), then allow living CAR-T cells to enter either through the bloodstream or straight into targeted 3D tumor boxes with exact cell conservation (Part B).

##### Part A — Target Expression, Dual-Target Coverage, and Antigen Burden (`alpha_CAR`, `N_CAR_pos_i`, `Ag_CAR_tot`)

```text
alpha_CAR      = 1 - ( 1 - alpha_CAR1 ) * ( 1 - alpha_CAR2 )   (for dual-target / tandem CAR-T)
N_CAR_pos_i(t) = Sum over s in Set_cancer of [ alpha_CAR(clone(s)) * N_i,s(t) ]
Ag_CAR_tot(t)  = Sum over i in Set_grid_active(t) of N_CAR_pos_i(t)
```

- **Why this term exists:** Engineered CAR-T cells only recognize the specific surface marker(s) built into their receptor (`alpha_CAR`), completely separate from the natural MHC antigens (`alpha_imm`) hunted by endogenous T cells in Step 18. Tracking `alpha_CAR` per clone lets CAR-negative mutants survive and cause clinical **antigen-negative relapse**.
- **Why this math form:**
  - *Dual-target OR-gate `1 - (1 - alpha_CAR1) * (1 - alpha_CAR2)`:* Represents probabilistic union across two targets. If a clone expresses *either* Antigen 1 or Antigen 2 at `1`, `alpha_CAR = 1` — meaning the tumor must lose *both* targets simultaneously to escape (`alpha_CAR1 = alpha_CAR2 = 0`).
  - *Antigen-weighted counts `N_CAR_pos_i` and `Ag_CAR_tot`:* Weighting each cancer state by `alpha_CAR(clone(s)) in [0, 1]` means dimly expressing clones stimulate less CAR-T proliferation (Eq. 19.4), less CRS (Step 16.1), and less memory reactivation (Eq. 19.2) than brightly expressing clones, while keeping counts strictly extensive across octree splits and merges.
- **Edge case:** If all surviving cancer clones mutate to `alpha_CAR = 0`, `N_CAR_pos_i = Ag_CAR_tot = 0` — shutting down CAR-T killing, local CAR-T proliferation, and tumor-driven CRS simultaneously.

##### Part B — Split IV vs. Direct Intratumoral Administration (`R_CAR`, `w_CAR_i`, Boluses)

```text
R_CAR(t)       = R_CAR_sys(t) + Sum over i in Set_grid_active(t) of R_CAR_inj(t, i)
R_CAR_inj(t,i) = w_CAR_i * R_CAR_loc(t)       (with Sum over i of w_CAR_i = 1)
```

- **Why this term exists:** In solid carcinomas, IV-infused CAR-T cells (`R_CAR_sys`, `Dose_CAR_sys`) often get trapped in the lungs, cause off-tumor organ damage (`Step 15b`), or bounce off high tumor fluid pressure and dense collagen (`f_bar_i` in Eq. 19.3). Direct intratumoral / locoregional injection (`R_CAR_inj`, `Dose_CAR_loc`) places active CAR-T cells directly inside the tumor core, bypassing vascular entry barriers completely.
- **Why this math form:** Normalizing the spatial needle-depot weights (`Sum w_CAR_i = 1`, conserved under Step 14 split/merge) guarantees total delivered living cells equal `R_CAR_loc` (or `Dose_CAR_loc`) identically. Adding the injection's liquid carrier medium into `Q_inj_i(t)` (Step 13.3) transiently raises local `P_fluid_i`, which physically helps push injected CAR-T cells outward from the needle depot via `rf_CAR * Q_fl_i_to_j` (Eq. 19.3).
- **Edge case:** Setting `R_CAR_loc = Dose_CAR_loc = 0` recovers standard IV CAR-T therapy; setting `R_CAR_sys = Dose_CAR_sys = 0` models pure intratumoral CAR-T therapy (from which cells can still gradually spill into `E_CAR_c` via `Efflux_CAR_i`).

**How the parts interact:** Part A defines what the CAR-T cells can "see" in every voxel, while Part B gives the schedule optimizer full control over *where* living CAR-T cells start — letting it compare IV infusion, split dosing, and multi-site intratumoral injection head-to-head against Step 15b off-tumor damage and Step 16 CRS caps.

**Symbol Intuition Table (Shared Across Equation 19.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `alpha_CAR(s)` | A | CAR target antigen level (`[0, 1]`) on clone `s` or healthy `lineage` | `1` = full target recognition; `0` = complete CAR-T escape (or healthy tissue sparing) |
| `N_CAR_pos_i(t)`, `Ag_CAR_tot(t)` | A | Local voxel and whole-tumor antigen-weighted cancer burden | Drives local CAR-T growth, antigen exhaustion, memory reactivation, and CRS engagement |
| `R_CAR_sys`, `Dose_CAR_sys` | B | Continuous IV infusion rate and bolus dose into blood pool `E_CAR_c` | Immediately raises circulating `E_CAR_c` (subject to solid-tumor entry barrier and off-tumor organ risk) |
| `R_CAR_loc`, `Dose_CAR_loc`, `w_CAR_i` | B | Intratumoral CAR-T rate/bolus and normalized depot weights (`sum = 1`) | Bypasses `f_bar_i` vascular exclusion and lowers initial blood `E_CAR_c` (less systemic off-tumor toxicity) |

---

#### Equation 19.2: Systemic Circulating CAR-T Effector (`E_CAR_c`) and Central Memory (`E_CAR_mem`) ODEs

**Master equations:**

```text
d_CAR_chemo(C_vec(t, comp)) = max( 0, Sum Add_CAR_q * h_CAR_q + Sum over q < r of Add_CAR_int_q,r * h_CAR_q * h_CAR_r )
d_mem_chemo(C_vec(t, c))    = max( 0, Sum Add_mem_q * h_mem_q + Sum over q < r of Add_mem_int_q,r * h_mem_q * h_mem_r )

dE_CAR_c / dt = R_CAR_sys(t)
              + r_homeo_CAR * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_c(t)
              + r_react * E_CAR_mem(t) * ( Ag_CAR_tot(t) / (K_react + Ag_CAR_tot(t)) )
              - k_to_mem * E_CAR_c(t)
              - ( d_CAR_c0 + d_CAR_chemo(C_vec(t, c)) ) * E_CAR_c(t)
              - Sum over i in Set_grid_active(t) of Influx_CAR_i(t)
              + Sum over i in Set_grid_active(t) of Efflux_CAR_i(t)

dE_CAR_mem / dt = k_to_mem * E_CAR_c(t)
                + r_homeo_mem * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_mem(t)
                - r_react * E_CAR_mem(t) * ( Ag_CAR_tot(t) / (K_react + Ag_CAR_tot(t)) )
                - ( d_mem_0 + d_mem_chemo(C_vec(t, c)) ) * E_CAR_mem(t)
```

**High-level structure:** Circulating CAR-T cells expand inside the same homeostatic blood cytokine space as natural T cells (Part A), bank long-lived central memory cells that wake back up if the tumor relapses (Part B), and lose cells to natural turnover, chemotherapy, or extravasation into tumor boxes (Part C).

##### Part A — Shared Lymphoid Homeostatic Expansion and Steroid Suppression (`f_niche`, `eta_dex_CAR`)

```text
+ r_homeo_CAR * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_c(t)
+ r_homeo_mem * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_mem(t)
```

- **Why this term exists:** Clinically, infusing CAR-T cells without prior lymphodepleting chemotherapy (like fludarabine/cyclophosphamide) leads to poor CAR-T engraftment because the patient's existing lymphocytes soak up all homeostatic IL-7 and IL-15 cytokines. Conversely, giving steroids (`dex`) to calm severe CRS or ICANS slows CAR-T expansion.
- **Why this math form:** Reusing Step 18's shared niche factor `f_niche(t) = max(0, 1 - (E_c + E_CAR_c + E_CAR_mem) / L_niche_max)` couples endogenous and engineered T cells mechanically: pre-CAR-T chemo slashes `E_c`, opening `f_niche -> 1` so even a modest CAR-T dose multiplies rapidly in blood; once `L_total_c` refills `L_niche_max`, homeostatic growth shuts off cleanly. Multiplying by `(1 - eta_dex_CAR * h_dex)` captures the exact clinical steroid trade-off without ever turning growth negative.
- **Edge case:** Without prior lymphodepletion (`E_c` near `L_niche_max`), `f_niche ~ 0`, starving circulating CAR-T expansion so only intratumoral antigen-driven growth (`Prolif_CAR_i`) can expand them.

##### Part B — Central Memory Formation and Relapse Reactivation (`k_to_mem`, `r_react`)

```text
- k_to_mem * E_CAR_c(t)  +  r_react * E_CAR_mem(t) * ( Ag_CAR_tot(t) / (K_react + Ag_CAR_tot(t)) )
```

- **Why this term exists:** Short-lived effector CAR-T cells (`d_CAR_c0` relatively large) die off weeks after infusion, yet durable remissions depend on a smaller pool of long-lived central memory CAR-T cells (`d_mem_0 << d_CAR_c0`) that patrol quietly for months and surge back into active effectors if residual target-positive cancer cells regrow.
- **Why this math form:** The conversion terms `k_to_mem * E_CAR_c` and `r_react * E_CAR_mem * Ag_CAR_tot / (K_react + Ag_CAR_tot)` appear with exact opposite signs in `dE_CAR_c / dt` and `dE_CAR_mem / dt`, conserving total systemic CAR-T cells during differentiation and reactivation. Saturating reactivation by `Ag_CAR_tot / (K_react + Ag_CAR_tot)` keeps memory quiet when the tumor is gone (`Ag_CAR_tot = 0`) and caps reactivation speed at `r_react` when tumor burden is huge.
- **Edge case:** Setting `k_to_mem = 0` (with `E_CAR_mem(0) = 0`) cleanly reduces the systemic CAR-T layer to a single circulating effector pool `E_CAR_c`.

##### Part C — Chemo Sequencing Sensitivity and Blood-Tumor Conservation (`d_CAR_chemo`, `Influx_CAR_i`, `Efflux_CAR_i`)

```text
- ( d_CAR_c0 + d_CAR_chemo(C_vec(t, c)) ) * E_CAR_c(t)
- Sum over i of Influx_CAR_i(t) + Sum over i of Efflux_CAR_i(t)
```

- **Why this term exists:** Chemotherapy does not distinguish engineered CAR-T cells from natural lymphocytes — giving lymphotoxic chemo *immediately after* CAR-T infusion wipes out the living drug you just infused! Meanwhile, subtracting `Influx_CAR_i` and adding `Efflux_CAR_i` conserves CAR-T cells strictly between blood and 3D tissue (and lets intratumorally injected CAR-T cells wash into blood `E_CAR_c` and seed `E_CAR_mem`).
- **Why this math form:** Putting `d_CAR_chemo` (with 2-way synergy/antagonism clamped by `max(0, ...)`) linearly on `E_CAR_c` and `E_CAR_mem` guarantees both pools remain strictly `>= 0`. Clinically, this creates an asymmetric sequencing constraint: chemo *before* CAR-T helps (opens `f_niche`, washes out before `t0`), whereas chemo *during/after* CAR-T kills `E_CAR_c` directly.
- **Edge case:** If CAR-T cells are injected intratumorally (`R_CAR_sys = 0`) and `k_eff_CAR_i > 0`, `+ Sum Efflux_CAR_i` gradually populates `E_CAR_c` and `E_CAR_mem` — creating systemic memory surveillance from a local needle injection.

**How the parts interact:** Parts A, B, and C capture the complete clinical life cycle of a living drug: pre-infusion lymphodepletion opens `f_niche` (Part A), chemo washes out before `t0` so `d_CAR_chemo` stays low (Part C), CAR-T cells expand and traffic into the tumor, and a long-lived `E_CAR_mem` reserve remains on guard after clearance (Part B).

**Symbol Intuition Table (Shared Across Equation 19.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `r_homeo_CAR`, `r_homeo_mem` | A | Homeostatic blood expansion rates of effector and memory CAR-T | Higher values produce stronger post-lymphodepletion blood peaks (and higher off-tumor/CRS risk) |
| `eta_dex_CAR` | A | Corticosteroid (`dex`) suppression of CAR-T expansion (`[0, 1]`) | Captures the trade-off of steroid CRS/ICANS rescue slowing down CAR-T proliferation |
| `k_to_mem`, `r_react`, `K_react` | B | Memory formation rate, relapse reactivation rate, and half-max tumor burden | Larger `k_to_mem` and smaller `d_mem_0` build durable long-term relapse protection; `k_to_mem = 0` omits memory |
| `d_CAR_c0`, `d_mem_0` | C | Natural turnover rates of circulating effector vs. memory CAR-T (`d_mem_0 << d_CAR_c0`) | Controls how long circulating effectors and memory surveillance persist without antigen |
| `d_CAR_chemo`, `d_mem_chemo` | C | Chemotherapy-induced killing of effector and memory CAR-T cells | Forces lymphodepleting chemo to finish and wash out *before* CAR-T infusion |

---

#### Equation 19.3: Solid-Tumor Entry Barrier and Conservative Neighbor Spread (`f_bar_i`, `Influx_CAR_i`, `J_CAR_A_i_to_j`, `CAR_nbr_flux`)

**Master equations:**

```text
Solid-tumor vascular entry barrier & blood exchange:
  f_bar_i(t)      = exp( -c_ecm_CAR * phi_ecm_i(t) ) * exp( -c_pres_CAR * max( 0, P_fluid_i(t) - P_0 ) )
  Influx_CAR_i(t) = k_inf_CAR_i * V_geom_i * f_bar_i(t) * ( 1 + eta_CAR_inf * h_lysis(t, i) ) * E_CAR_c(t)
  Efflux_CAR_i(t) = k_eff_CAR_i * E_CAR_iA(t)

Conservative neighbor-to-neighbor spread across shared face (i, j):
  J_CAR_A_i_to_j(t) = ( Area_ij / d_ij ) * exp( -c_ecm_CAR * phi_ecm_ij(t) ) * ( E_CAR_iA(t) / V_geom_i )
                    * ( D_CAR * exp( chi_CAR * ( h_lysis(t, j) - h_lysis(t, i) ) )
                        + mu_CAR_adv * max( 0, P_solid_i(t) - P_solid_j(t) ) )
                    + rf_CAR * Q_fl_i_to_j * ( E_CAR_iA(t) / V_geom_i )

  J_CAR_X_i_to_j(t) = ( Area_ij / d_ij ) * exp( -c_ecm_CAR * phi_ecm_ij(t) ) * ( E_CAR_iX(t) / V_geom_i )
                    * ( D_CARX + mu_CAR_adv * max( 0, P_solid_i(t) - P_solid_j(t) ) )
                    + rf_CAR * Q_fl_i_to_j * ( E_CAR_iX(t) / V_geom_i )

  CAR_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_CAR_A_j_to_i(t) - J_CAR_A_i_to_j(t) )
  CAR_nbr_flux_iX(t) = Sum over j in Nbr_i(t) of ( J_CAR_X_j_to_i(t) - J_CAR_X_i_to_j(t) )
```

**High-level structure:** Circulating CAR-T cells trying to enter a solid tumor from blood must fight past both dense collagen and elevated tumor fluid pressure (Part A), while CAR-T cells already inside the tumor — especially from an intratumoral needle bolus — spread across neighbor faces via crawling, chemotaxis, solid-pressure pushing, and outward carrier-fluid flow with exact face conservation (Part B).

##### Part A — Dual Physical Exclusion Barrier (`f_bar_i`) and Vascular Trafficking (`Influx_CAR_i`, `Efflux_CAR_i`)

```text
f_bar_i(t)      = exp( -c_ecm_CAR * phi_ecm_i(t) ) * exp( -c_pres_CAR * max( 0, P_fluid_i(t) - P_0 ) )
Influx_CAR_i(t) = k_inf_CAR_i * V_geom_i * f_bar_i(t) * ( 1 + eta_CAR_inf * h_lysis(t, i) ) * E_CAR_c(t)
```

- **Why this term exists:** One of the biggest reasons CAR-T therapy cures blood cancers yet struggles in solid carcinomas is physical exclusion: thick desmoplastic collagen (`phi_ecm_i`) and high interstitial fluid pressure (`P_fluid_i > P_0`, Step 13) physically block circulating CAR-T cells from crossing out of blood vessels into the tumor interior.
- **Why this math form:**
  - *Product of two decaying exponentials in `(0, 1]`:* Both dense ECM (`c_ecm_CAR * phi_ecm_i`) and excess fluid pressure (`c_pres_CAR * max(0, P_fluid_i - P_0)`) smoothly choke off extravasation without ever flipping `Influx_CAR_i` negative; clamping pressure excess at `max(0, P_fluid_i - P_0)` ensures underfilled boxes (`P_fluid_i < P_0`) do not artificially amplify vascular entry past `1`.
  - *Octree invariance via `k_inf_CAR_i * V_geom_i`:* Scales influx linearly with box volume while keeping `f_bar_i` and `h_lysis` intensive, so splitting or merging boxes leaves total CAR-T entry invariant.
- **Edge case:** In a high-pressure fibrotic tumor (`f_bar_i << 1`), IV infusion struggles to get CAR-T cells inside — unless prior chemo/radiation lowers `P_fluid_i`, MMP degrades `phi_ecm_i`, or direct intratumoral injection (`R_CAR_inj`) bypasses `Influx_CAR_i` altogether.

##### Part B — Four-Mechanism Conservative Spread Out of a Needle Depot (`J_CAR_A_i_to_j`, `J_CAR_X_i_to_j`)

```text
J_CAR_A_i_to_j(t) = ( Area_ij / d_ij ) * exp( -c_ecm_CAR * phi_ecm_ij(t) ) * ( E_CAR_iA(t) / V_geom_i )
                  * ( D_CAR * exp( chi_CAR * ( h_lysis(t, j) - h_lysis(t, i) ) )
                      + mu_CAR_adv * max( 0, P_solid_i(t) - P_solid_j(t) ) )
                  + rf_CAR * Q_fl_i_to_j * ( E_CAR_iA(t) / V_geom_i )
```

- **Why this term exists:** When millions of CAR-T cells are injected directly into a few depot boxes (`w_CAR_i`), pure slow crawling (`D_CAR`) alone would leave them stuck inside the needle track. In reality, they disperse outward through four parallel physical mechanisms: (1) active crawling (`D_CAR`), (2) chemotaxis toward dying/necrotic `h_lysis` zones (`chi_CAR`), (3) solid-pressure pushing when dense CAR-T boluses overstuff the depot (`mu_CAR_adv`), and (4) passive convective carry by the outward injection carrier fluid (`rf_CAR * Q_fl_i_to_j`).
- **Why this math form:**
  - *Upwind density `E_CAR_iA(t) / V_geom_i` across every term:* Every outgoing flux is strictly non-negative and proportional to source box `i`'s cell density, guaranteeing `E_CAR_iA` never goes negative and ensuring flat equilibrium (`J_i_to_j = J_j_to_i`) across unequal-sized octree boxes when densities, pressures, and `h_lysis` match.
  - *Exact face conservation:* Subtracting `J_CAR_A_i_to_j` from box `i` and adding the exact same term to neighbor `j` guarantees zero CAR-T cells are created or lost during spatial dispersion.
  - *Exhausted pool `J_CAR_X_i_to_j`:* Exhausted CAR-T cells lose chemotaxis (`chi_CAR = 0`) and crawl slower (`D_CARX <= D_CAR`), yet still get passively pushed by solid pressure (`mu_CAR_adv`) and fluid flow (`rf_CAR * Q_fl_i_to_j`).
- **Edge case:** Because cells are far larger than small-molecule drugs, `rf_CAR` is typically small (`<< 1`), becoming important mainly during high-pressure intratumoral liquid injection (`Q_inj_i > 0`).

**How the parts interact:** Parts A and B directly contrast the two delivery routes: IV CAR-T is bottlenecked by `f_bar_i` at the tumor border (Part A), while intratumoral CAR-T skips `f_bar_i` and relies on Part B's combined pressure-pushing, carrier-fluid convection, and chemotaxis to spread from the needle site through the tumor mass.

**Symbol Intuition Table (Shared Across Equation 19.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `c_ecm_CAR`, `c_pres_CAR` | A, B | Exclusion sensitivities to dense collagen (`phi_ecm_i`) and excess fluid pressure (`P_fluid_i - P_0`) | Larger values sharply block IV CAR-T entry into solid tumors; `0` removes physical entry barriers |
| `k_inf_CAR_i`, `k_eff_CAR_i`, `eta_CAR_inf` | A | Vascular extravasation rate per volume, tissue exit rate, and lysis recruitment boost | High `k_inf_CAR_i` in `Set_Nc`, near `0` in `Set_Np`; `k_eff_CAR_i > 0` lets injected CAR-T spill into blood `E_CAR_c` |
| `D_CAR`, `D_CARX`, `chi_CAR` | B | Active/exhausted CAR-T tissue crawling diffusivities and lysis chemotaxis | Higher `D_CAR` and `chi_CAR` help CAR-T cells infiltrate deep into hypoxic `Set_Np` tumor cores |
| `mu_CAR_adv` | B | Solid-pressure pushing mobility across shared faces | Helps densely packed intratumoral CAR-T depots spread outward into lower-pressure neighbors |
| `rf_CAR` | B | Passive fluid-drag carry factor (`[0, 1]`) riding on Step 13's `Q_fl_i_to_j` | Non-zero values let injection carrier fluid sweep CAR-T cells outward from the needle track; `0` disables fluid carry |

---

#### Equation 19.4: Local CAR-T Proliferation, Solid-Tumor Exhaustion, and Voxel ODEs (`Prolif_CAR_i`, `mu_exh_CAR_i`, `mu_rec_CAR_i`, `dE_CAR_iA / dt`, `dE_CAR_iX / dt`)

**Master equations:**

```text
Prolif_CAR_i(t) = rho_CAR_loc * phi_crowd_imm_i(t) * ( 1 + g_IL2_CAR * h_IL2(t, i) )
                * ( 1 - eta_dex_CAR * h_dex(t, i) )
                * ( N_CAR_pos_i(t) / (K_prolif_CAR * V_geom_i + N_CAR_pos_i(t)) ) * E_CAR_iA(t)

mu_exh_CAR_i(t) = ( mu_tonic_CAR
                    + mu_ag_exh * ( N_CAR_pos_i(t) / (K_exh_CAR * V_geom_i + N_CAR_pos_i(t)) )
                    + mu_pdl1_CAR * phi_evade_i(t) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                * ( 1 + c_hyp_CAR * ( 1 - h_O2(t, i) ) + c_acid_CAR * h_add_acid(t, i) )

mu_rec_CAR_i(t) = mu_rec_CAR0 * ( 1 + g_rec_PD1_CAR * h_PD1(t, i) + g_rec_IL2_CAR * h_IL2(t, i) )

dE_CAR_iA / dt  = R_CAR_inj(t, i) + Influx_CAR_i(t) - Efflux_CAR_i(t) + Prolif_CAR_i(t)
                - mu_exh_CAR_i(t) * E_CAR_iA(t) + mu_rec_CAR_i(t) * E_CAR_iX(t)
                - ( d_CAR_loc0 + d_CAR_chemo(C_vec_i(t)) ) * E_CAR_iA(t)
                + CAR_nbr_flux_iA(t)

dE_CAR_iX / dt  = mu_exh_CAR_i(t) * E_CAR_iA(t) - mu_rec_CAR_i(t) * E_CAR_iX(t)
                - ( d_CARX_loc0 + d_CAR_chemo(C_vec_i(t)) ) * E_CAR_iX(t)
                + CAR_nbr_flux_iX(t)
```

**High-level structure:** Active CAR-T cells multiply right inside tumor boxes whenever they encounter target-positive cancer cells (Part A), burn out from three distinct solid-tumor exhaustion mechanisms unless rescued by anti-PD-1 or IL-2 (Part B), and conserve local counts across active and exhausted states inside two coupled voxel ODEs (Part C).

##### Part A — Antigen-Driven, Crowding-Limited Local Expansion (`Prolif_CAR_i`)

```text
Prolif_CAR_i(t) = rho_CAR_loc * phi_crowd_imm_i(t) * ( 1 + g_IL2_CAR * h_IL2(t, i) )
                * ( 1 - eta_dex_CAR * h_dex(t, i) )
                * ( N_CAR_pos_i(t) / (K_prolif_CAR * V_geom_i + N_CAR_pos_i(t)) ) * E_CAR_iA(t)
```

- **Why this term exists:** Unlike conventional drugs that only dilute and decay after dosing, CAR-T is a **living drug** that self-amplifies specifically where target-positive cancer cells live (creating dramatic local expansion — and visible MRI pseudoprogression via `VolCell_i` in Step 11.1 — plus mitosis water demand in Step 11.4).
- **Why this math form:**
  - *Octree-invariant target saturation `N_CAR_pos_i / (K_prolif_CAR * V_geom_i + N_CAR_pos_i)`:* Dividing top and bottom by `V_geom_i` makes expansion depend purely on local target cell **density**, shutting off cleanly once target cells are cleared (`N_CAR_pos_i = 0`) and capping division speed at `rho_CAR_loc` in dense tumors.
  - *Mechanical crowding `phi_crowd_imm_i(t)`:* Prevents rapidly dividing CAR-T cells from packing a fixed Eulerian box past `phi_max_i`.
  - *IL-2 boost & steroid brake `(1 + g_IL2_CAR * h_IL2) * (1 - eta_dex_CAR * h_dex)`:* Captures combination synergy with local/systemic IL-2 and suppression during steroid CRS rescue.
- **Edge case:** In healthy margin boxes without cancer targets (`N_CAR_pos_i = 0`), local CAR-T proliferation stops cleanly (`Prolif_CAR_i = 0`).

##### Part B — Three-Pathway Solid-Tumor Exhaustion (`mu_exh_CAR_i`) and Reinvigoration (`mu_rec_CAR_i`)

```text
mu_exh_CAR_i(t) = ( mu_tonic_CAR
                    + mu_ag_exh * ( N_CAR_pos_i(t) / (K_exh_CAR * V_geom_i + N_CAR_pos_i(t)) )
                    + mu_pdl1_CAR * phi_evade_i(t) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                * ( 1 + c_hyp_CAR * ( 1 - h_O2(t, i) ) + c_acid_CAR * h_add_acid(t, i) )

mu_rec_CAR_i(t) = mu_rec_CAR0 * ( 1 + g_rec_PD1_CAR * h_PD1(t, i) + g_rec_IL2_CAR * h_IL2(t, i) )
```

- **Why this term exists:** Even after CAR-T cells penetrate a solid tumor, they frequently stall because of three additive exhaustion drivers unique to engineered receptors: (1) **tonic signaling** (`mu_tonic_CAR` — CAR receptors spontaneously clustering and burning out the cell even without antigen), (2) **chronic antigen overstimulation** (`mu_ag_exh` — nonstop target engagement in dense masses), and (3) **tumor PD-L1 checkpoint suppression** (`mu_pdl1_CAR * phi_evade_i`), all worsened by hypoxic and acidic solid cores.
- **Why this math form:** Separating the three pathways inside the first parentheses lets combination anti-PD-1 therapy (`1 - eta_PD1_CAR * h_PD1`) block *only* the PD-L1 pathway while honestly leaving tonic signaling and chronic antigen overstimulation intact — explaining why adding anti-PD-1 helps CAR-T in PD-L1-high tumors yet does not make CAR-T invincible. Multiplying by `K_exh_CAR * V_geom_i` preserves octree invariance, and using centered `h_add_acid` (Step 7a) guarantees normal arterial pH adds zero fake exhaustion.
- **Edge case:** Setting `mu_tonic_CAR` high models an unstable CAR construct that burns out quickly even in healthy tissue; setting `eta_PD1_CAR > 0` and `g_rec_PD1_CAR > 0` models the dual benefit of combining CAR-T with anti-PD-1 (blocking new PD-L1 exhaustion while reviving `E_CAR_iX -> E_CAR_iA`).

##### Part C — Coupled Active (`E_CAR_iA`) and Exhausted (`E_CAR_iX`) Voxel ODEs

```text
dE_CAR_iA / dt = R_CAR_inj + Influx_CAR_i - Efflux_CAR_i + Prolif_CAR_i
               - mu_exh_CAR_i * E_CAR_iA + mu_rec_CAR_i * E_CAR_iX - (d_CAR_loc0 + d_CAR_chemo) * E_CAR_iA + CAR_nbr_flux_iA
dE_CAR_iX / dt = mu_exh_CAR_i * E_CAR_iA - mu_rec_CAR_i * E_CAR_iX - (d_CARX_loc0 + d_CAR_chemo) * E_CAR_iX + CAR_nbr_flux_iX
```

- **Why this term exists:** Tracks living injected/infiltrated CAR-T cells across active killers and dormant exhausted reserves inside every 3D voxel.
- **Why this math form:** Exhaustion (`mu_exh_CAR_i * E_CAR_iA`) and reinvigoration (`mu_rec_CAR_i * E_CAR_iX`) transfer cells conservatively between the two pools, while every loss term multiplies its own state so both `E_CAR_iA` and `E_CAR_iX` stay strictly `>= 0`.
- **Edge case:** Because `E_CAR_iA + E_CAR_iX` enters `VolCell_i` (Step 11.1), even a mass of burned-out exhausted CAR-T cells continues occupying space and raising local pressure until they clear via `d_CARX_loc0`.

**How the parts interact:** Parts A and B create a classic solid-tumor race: inside a well-oxygenated rim, `Prolif_CAR_i` can outpace `mu_exh_CAR_i` and clear cancer cells rapidly; inside a hypoxic, acidic, PD-L1-rich core, `mu_exh_CAR_i` overtakes `Prolif_CAR_i` and turns infiltrating CAR-T cells into helpless `E_CAR_iX` unless anti-PD-1, IL-2, or tumor debulking tips the balance.

**Symbol Intuition Table (Shared Across Equation 19.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `rho_CAR_loc`, `K_prolif_CAR` | A | Peak local CAR-T division rate and half-max target cancer density | Higher `rho_CAR_loc` creates stronger in-tumor living-drug amplification (and larger CRS spikes in Step 16) |
| `g_IL2_CAR` | A | Local IL-2 fold-boost to intratumoral CAR-T division | Amplifies local CAR-T burst when co-delivered with IL-2; `0` decouples CAR-T growth from IL-2 |
| `mu_tonic_CAR`, `mu_ag_exh`, `K_exh_CAR` | B | Spontaneous tonic burnout and chronic antigen-overstimulation exhaustion | High `mu_tonic_CAR` or `mu_ag_exh` drains `E_CAR_iA` into `E_CAR_iX` even under full anti-PD-1 blockade |
| `mu_pdl1_CAR`, `eta_PD1_CAR` | B | Tumor PD-L1 exhaustion rate on CAR-T and local anti-PD-1 blockade efficiency | Determines how strongly adding anti-PD-1 rescues solid-tumor CAR-T function |
| `c_hyp_CAR`, `c_acid_CAR` | B | Hypoxia and excess-acidosis (`h_add_acid`) exhaustion multipliers | High values protect hypoxic/acidic `Set_Np` tumor cores against CAR-T attack |
| `mu_rec_CAR0`, `g_rec_PD1_CAR`, `g_rec_IL2_CAR` | B | Baseline and immunotherapy-boosted CAR-T reinvigoration (`E_CAR_iX -> E_CAR_iA`) | Higher values wake dormant exhausted CAR-T cells back up when anti-PD-1 or IL-2 arrives |

---

#### Equation 19.5: Ratio-Dependent CAR-T Killing Hazard, Healthy-Margin Guard, and Epitope Spreading (`N_CAR_target_all_i`, `r_CAR_i`, `h_CAR`, `haz_death_CAR_i`)

```text
N_CAR_target_all_i(t) = N_cancer_i(t) + Sum over s in Set_healthy with alpha_CAR(s) > 0 of N_i,s(t)
r_CAR_i(t)            = E_CAR_iA(t) / ( N_CAR_target_all_i(t) + eps_T * V_geom_i )
h_CAR(t, i)           = ( r_CAR_i(t)^p_car ) / ( r_CAR_i(t)^p_car + r50_car^p_car )

haz_death_CAR_i(s, t) = A_CAR * alpha_CAR(s)
                      * ( 1 - b_pdl1_CAR * p_evade_eff(s) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                      * h_CAR(t, i)
```

*(where `p_evade_eff(s) = p_evade(clone(s))` for `s in Set_cancer`, and `0` for `s in Set_healthy`)*

**Core idea:** Active CAR-T cells kill target-expressing cells based on the local effector-to-target ratio (`r_CAR_i`) — including any CAR-target-bearing healthy margin cells in the denominator so a handful of stray CAR-T cells cannot artificially wipe out healthy margin tissue — while automatically triggering secondary natural T-cell immunity (**epitope spreading**) through the deaths they cause.

**Why it is shaped this way:**
- **Why `N_CAR_target_all_i` includes healthy cells with `alpha_CAR(s) > 0`:** In Step 18.5, endogenous T cells ignore healthy tissue (`alpha_imm = 0`), so dividing by `N_cancer_i` alone works cleanly. For CAR-T, however, resident healthy margin cells (`Set_healthy`) can weakly express the CAR target (`alpha_CAR(lineage) > 0`) to model local on-target/off-tumor margin injury. If `r_CAR_i` only put `N_cancer_i` in the denominator, then in a pure healthy margin box (`N_cancer_i = 0`, `10,000` weakly target-positive healthy cells), `r_CAR_i` would divide by tiny `eps_T * V_geom_i` and explode — letting 5 stray CAR-T cells kill 10,000 healthy cells at full saturating speed `A_CAR * alpha_CAR`! Including target-expressing healthy cells in `N_CAR_target_all_i` preserves exact handling-time physics everywhere while staying octree scale-invariant.
- **Saturating ratio Hill curve `h_CAR(t, i) in [0, 1]`:** Caps per-cell killing hazard smoothly at `A_CAR` when CAR-T cells vastly outnumber targets (`r_CAR_i >> r50_car`), and throttles killing when CAR-T cells are overwhelmed by a dense mass (`r_CAR_i << r50_car`).
- **State-specific `alpha_CAR(s)` and `p_evade_eff(s)`:** Multiplying by `alpha_CAR(s)` instantly grants complete immunity to antigen-loss mutants (`alpha_CAR = 0`) and healthy lineages lacking the marker, while setting `p_evade_eff(s) = 0` for `Set_healthy` reflects that healthy cells do not deploy tumor-clone checkpoint evasion shields (`p_evade(clone)`), whereas PD-L1-high cancer clones shield themselves until local anti-PD-1 (`eta_PD1_CAR * h_PD1`) strips the shield away.
- **Emergent epitope spreading (no extra equations required):** Because `haz_death_CAR_i` adds straight into Step 7c's Stage 1 `death` hazard (and Step 7e's `immune_lysis` mode), every cancer cell killed by CAR-T generates real `TrueDeath_i,s(t, immune_lysis)` counts. Those deaths automatically feed `Prod_lysis` (Step 17c, recruiting macrophages and endogenous T cells) and `Ag_tot(t)` (Step 18a, priming systemic endogenous T cells `E_c` against *all* antigens `alpha_imm` of the dying cancer cells) — waking up the patient's own T cells to hunt down CAR-negative (`alpha_CAR = 0`) escape clones!

**Extreme-case checks:**
- *Antigen-negative escape clone (`alpha_CAR = 0`):* `haz_death_CAR_i = 0` identically; only chemotherapy, radiation, ablation, or epitope-spread endogenous T cells (`haz_death_Tcell_i`) can eliminate that clone.
- *Stray CAR-T cells in healthy margin (`N_cancer_i = 0`, `10,000` healthy cells with small `alpha_CAR = 0.05`, `E_CAR_iA = 5`):* `r_CAR_i ~ 5 / 10,000 = 0.0005` stays tiny, keeping `h_CAR` realistic and preventing unphysical margin collapse.
- *No active CAR-T cells (`E_CAR_iA = 0`):* `r_CAR_i = 0 -> h_CAR = 0 -> haz_death_CAR_i = 0`.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `N_CAR_target_all_i(t)` | Total cancer cells plus CAR-target-expressing healthy cells in box `i` | Prevents `r_CAR_i` denominator blow-up in cancer-free healthy margin boxes |
| `r_CAR_i(t)`, `r50_car`, `p_car` | Local CAR-T-to-target ratio, half-max kill ratio, and Hill steepness | Higher `r_CAR_i` (more `E_CAR_iA` or debulked targets) drives `h_CAR -> 1`; smaller `r50_car` means deadlier serial killing |
| `A_CAR` | Peak CAR-T killing hazard rate (`1 / time`) at saturating ratio | Directly scales maximum per-cell CAR-T lethality; `0` disables CAR-T killing |
| `alpha_CAR(s)` | Target marker expression (`[0, 1]`) on cancer clone or healthy lineage | `0` grants total immunity (antigen escape or normal-tissue sparing); `> 0` on healthy margin models local bystander injury |
| `b_pdl1_CAR`, `p_evade_eff(s)` | Checkpoint shielding of CAR-T lysis (`0` for `Set_healthy`) | High tumor PD-L1 dampens CAR-T killing until local anti-PD-1 (`eta_PD1_CAR * h_PD1`) disinhibits it |

---

### Intuition for Step 20: Physical Interventions (Surgery, Ablation, and Radiotherapy)

*[<- Back to Step 20 Equations](#step-20-physical-interventions-surgery-ablation-and-radiotherapy)*

---

#### Equation 20.1: Surgical Resection Operator — Margin Excision, Cavity Filling, and PK/Octree Closure

**Master equations:**

```text
Tissue removal inside targeted 3D resection set i in Set_int (affected fraction f_int_i in [0, 1]):
  N_i,s(t_int+) ~ Binomial( N_i,s(t_int-), 1 - f_int_i )    (or Round( (1 - f_int_i) * N_i,s(t_int-) ))
  Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX, ECMamt_i, VolDead_i, VolOther_i, Amt_q(t_int-, i) by (1 - f_int_i)

Option A1 (Resection cavity retained, default):
  V_phys_remaining_i = ( 1 - f_int_i ) * V_phys_i(t_int-)
  VolFluid_i(t_int+) = max( VolFluid_min_i,
                            ( 1 - f_int_i ) * VolFluid_i(t_int-) + max( 0, V_geom_i - V_phys_remaining_i ) )
  - For i in Set_Nc \ Set_loc_q: subtract excised drug f_int_i * Amt_q(t_int-, i) from Amt_q(t_int-, c).
  - If f_int_i = 1: reclassify Set_Nc -> Set_Np (L_vasc_i -> 0) and subtract AV_q(i) from AV_q(c).

Option A2 (Sutured / closed excision):
  - Mark fully excised boxes (f_int_i = 1) inactive, subtract AV_q(i) and Amt_q from c if in Set_Nc,
    reconnect opposing margin boxes (update Nbr_i, Area_ij, d_ij, k_diff_q), and lock incomplete
    8-sibling groups touching the seam against 8-to-1 merges in Step 14.
```

**High-level structure:** Surgery physically cuts a chosen fraction `f_int_i` of all living, structural, and chemical material completely *out* of the patient (Part A), then resolves the vacated 3D box volume either by filling the cavity with neutral surgical fluid (Part B) or by deleting the boxes and stitching the margins together (Part C) while keeping blood drug mass and octree geometry strictly consistent.

##### Part A — Proportional Tissue Excision and Stochastic Surgical Margins (`f_int_i`)

```text
N_i,s(t_int+) ~ Binomial( N_i,s(t_int-), 1 - f_int_i )
Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX, ECMamt_i, VolDead_i, VolOther_i, Amt_q(t_int-, i) by (1 - f_int_i)
```

- **Why this term exists:** Unlike chemotherapy, ablation, or radiation, a scalpel removes cells, collagen scaffold, dead cores, immune cells, and local drug completely out of the body — so excised cells leave **zero** dead debris (`VolDead_inflow_i = 0`), release **zero** necrotic lysis toxins (`Prod_lysis = 0`), and generate **zero** antigen priming (`Ag_tot = 0`).
- **Why this math form:**
  - *Continuous fraction `f_int_i in [0, 1]`:* Setting `f_int_i = 1` inside the bulk tumor mass models complete macroscopic removal, while setting `0 < f_int_i < 1` along border boxes naturally captures **R0 vs. R1 surgical margins** (microscopic residual tumor cells left behind at the cut edge).
  - *Binomial survival draw `Binomial(N_i,s, 1 - f_int_i)`:* Keeps post-surgery cell counts exact integers and preserves crucial stochastic relapse risk — if a margin box holds 5 resistant stem-like cells and `f_int_i = 0.9`, some realizations clear all 5 (cure) while others leave 1–2 survivors that seed local recurrence.
- **Edge case:** Outside the surgical zone (`f_int_i = 0` or `i` not in `Set_int`), nothing changes; inside the full excision zone (`f_int_i = 1`), all cells, ECM, debris, and local drug drop identically to `0`.

##### Part B — Option A1: Fluid-Filled Resection Cavity and Hydration Floor Guard

```text
V_phys_remaining_i = ( 1 - f_int_i ) * V_phys_i(t_int-)
VolFluid_i(t_int+) = max( VolFluid_min_i,
                          ( 1 - f_int_i ) * VolFluid_i(t_int-) + max( 0, V_geom_i - V_phys_remaining_i ) )
```

- **Why this term exists:** On a fixed 3D Eulerian grid, simply zeroing out a box leaves `V_phys_i = 0`, which would trigger a massive artificial negative suction spike (`P_fluid_i = P_0 - K_fluid`) in Step 13. In real surgery, an unsutured resection cavity fills immediately with seroma / surgical fluid at atmospheric baseline pressure (`P_0`), and surrounding healthy tissue gradually relaxes inward (via Step 12's resting solid pressure) as fluid drains away.
- **Why this math form:**
  - *Inner `max(0, V_geom_i - V_phys_remaining_i)`:* Adds just enough seroma fluid to bring an underfilled cavity up to `V_phys_i(t_int+) = V_geom_i` (so `P_fluid_i = P_0`), while preventing a negative subtraction if a partially cut margin box (`0 < f_int_i < 1`) was so tightly overstuffed beforehand that `V_phys_remaining_i` still exceeds `V_geom_i`.
  - *Outer `max(VolFluid_min_i, ...)`:* Guarantees that scaling `VolFluid_i` by `(1 - f_int_i)` can never push free interstitial water below Step 11's hard floor `VolFluid_min_i`.
- **Edge case:** For a completely excised box (`f_int_i = 1`), `V_phys_remaining_i = 0`, so `VolFluid_i(t_int+) = V_geom_i` (a pure fluid-filled cavity with `phi_solid_i = 0`, `P_solid_i = 0`, and `P_fluid_i = P_0`).

##### Part C — Systemic PK Conservation and Option A2 Sutured Seam Lock

```text
For i in Set_Nc \ Set_loc_q: subtract f_int_i * Amt_q(t_int-, i) from Amt_q(t_int-, c)
If f_int_i = 1: reclassify Set_Nc -> Set_Np (L_vasc_i -> 0) and subtract AV_q(i) from AV_q(c)
```

- **Why this term exists:** If a well-perfused tumor box (`Set_Nc \ Set_loc_q`) holding neoadjuvant chemotherapy is cut out and dropped into a pathology tray, the drug trapped inside that tissue physically leaves the patient's body — and a hollow fluid cavity no longer contains functioning capillaries (`L_vasc_i -> 0`).
- **Why this math form:** Subtracting `f_int_i * Amt_q(t_int-, i)` from `Amt_q(t_int-, c)` conserves systemic drug mass for *both* partial margin cuts and full excisions without artificially concentrating blood plasma; when `f_int_i = 1`, subtracting `AV_q(i)` from `AV_q(c)` and moving `i` to `Set_Np` stops blood from treating the empty fluid cavity as a well-perfused organ. Under **Option A2** (deleting fully excised boxes to model stitched surgical closure), locking incomplete 8-sibling groups along the stitched seam protects Step 14's cuboidal octree merge rule from breaking.
- **Edge case:** Option A1 keeps the entire 3D octree intact with zero topological surgery on neighbor pointers, which is why it serves as the clean default.

**How the parts interact:** Surgery acts as an instantaneous zero-debris debulking operator — lowering `N_cancer_i` dramatically (which spikes the effector-to-target ratios `r_imm_i` and `r_CAR_i` in Steps 18–19 so adjuvant immunotherapy can finish off microscopic margin cells) without creating a necrotic core or systemic organ toxicity.

**Symbol Intuition Table (Shared Across Equation 20.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Set_int`, `f_int_i` | A, B, C | Targeted 3D resection boxes and fraction removed (`1` = core, `< 1` = margin) | Higher `f_int_i` leaves fewer microscopic R1 residual cells; `0` leaves box `i` untouched |
| `V_phys_remaining_i` | B | Remaining physical tissue volume `(1 - f_int_i) * V_phys_i(t_int-)` after cutting | Determines how much seroma fluid is needed to refill the box back to `V_geom_i` |
| `VolFluid_i(t_int+)` | B | Post-resection fluid volume protected by `VolFluid_min_i` and `V_geom_i` | Prevents vacuum suction spikes (`P_fluid < P_0`) and hydration-floor violations at `t_int+` |
| `f_int_i * Amt_q`, `AV_q(i)` | C | Drug mass and apparent distribution volume physically removed from blood pool `c` | Keeps systemic blood concentration `C_q(t, c)` exact when neoadjuvant-treated tissue is excised |

---

#### Equation 20.2: In-Situ Local Ablation — In-Place Necrosis, Vascular Collapse, and Immediate Hooks

**Master equations:**

```text
In-place killing for every i in Set_int and s in Set_live:
  TrueDeath_ablate_i,s ~ Binomial( N_i,s(t_int-), f_int_i )   (or Round( f_int_i * N_i,s(t_int-) ))
  N_i,s(t_int+)        = N_i,s(t_int-) - TrueDeath_ablate_i,s
  Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX by (1 - f_int_i)

Immediate post-intervention hooks at t_int+ (with mode = ablation_necrosis):
  - Feed TrueDeath_ablate_i,s into VolDead_inflow_i, deathWaterRate_i (Step 11.5),
    Prod_lysis (Step 17.3), and Ag_tot (Step 18.1).
  - Add TrueDeath_ablate_i,s into TrueDeath_i,s(t + dt, ablation_necrosis) for next step's Step 1a.
  - Immediately update VolDead_i <- VolDead_i + VolDead_inflow_i,
    VolFluid_i <- VolFluid_i + deathWaterRate_i * dt, then recompute VolCell_i and V_phys_i.
  - In lethal core (f_int_i near 1): reclassify Set_Nc -> Set_Np (update AV_q(c), Amt_q(c)),
    drop L_vasc_i and k_inf_i toward 0, and leave ECMamt_i in place as denatured scaffold.
```

**High-level structure:** Unlike surgery, local ablation (cryoablation, RFA, microwave, HIFU) destroys cells **in place** regardless of cell cycle or drug resistance (Part A), turns the targeted mass into an avascular, debris-choked necrotic zone (Part B), and injects immediate volume and immune-alarm updates into the simulation timeline (Part C).

##### Part A — State-Agnostic In-Place Cell and Immune Destruction (`TrueDeath_ablate_i,s`)

```text
TrueDeath_ablate_i,s ~ Binomial( N_i,s(t_int-), f_int_i )
N_i,s(t_int+)        = N_i,s(t_int-) - TrueDeath_ablate_i,s
Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX by (1 - f_int_i)
```

- **Why this term exists:** Extreme heat or freezing physically denatures proteins and shatters cell membranes indiscriminately — killing resting `G0` cells, stem-like `mat = 0` cells, hypoxic cells, and multi-drug-resistant clones alike, while also wiping out local immune cells sitting inside the burn/freeze zone.
- **Why this math form:** Unlike surgery (which simply deletes cells), recording `TrueDeath_ablate_i,s = N_i,s(t_int-) - N_i,s(t_int+)` explicitly tracks every single killed cell so its physical carcass, intracellular water, DAMP spill, and tumor antigens stay inside the patient. Using a spatial profile `f_int_i` (`~1` near the probe tip, tapering down in the sub-lethal transition rim) reproduces real thermal/cryo ablation zones cleanly.
- **Edge case:** In the transition rim (`0 < f_int_i < 1`), surviving cells sit right next to a huge cloud of newly released necrotic debris and DAMPs, directly testing whether local ablation triggers immune clearance of the rim or lets surviving rim clones regrow.

##### Part B — Denatured Scaffold and Microvascular Collapse (`Set_Nc -> Set_Np`, `L_vasc_i -> 0`)

```text
Lethal core (f_int_i near 1):
  Set_Nc -> Set_Np (update AV_q(c), Amt_q(c)),   L_vasc_i -> 0,   k_inf_i -> 0,   ECMamt_i retained
```

- **Why this term exists:** Cooking or freezing tissue thromboses and destroys blood capillaries inside the lethal core while leaving cooked collagen fibers (`ECMamt_i`) physically standing in place.
- **Why this math form:** Reclassifying ablated core boxes from `Set_Nc` to `Set_Np` (and moving their `AV_q(i)`, `Amt_q` out of central blood `c`) while dropping `L_vasc_i` and `k_inf_i` toward `0` captures real post-ablation pathophysiology: systemic drugs and blood macrophages can no longer jump straight into the dead core from capillaries — macrophages must infiltrate from the viable outer rim and gradually chew through `VolDead_i` via Step 11.6.
- **Edge case:** Retaining `ECMamt_i` keeps `phi_solid_i` realistic so the ablated mass shrinks gradually over weeks on simulated MRI (matching clinical post-ablation imaging) instead of vanishing instantaneously.

##### Part C — Immediate `t_int+` Bookkeeping (Closing Step 21's Timing Loop)

```text
Add TrueDeath_ablate_i,s into TrueDeath_i,s(t + dt, ablation_necrosis)
VolDead_i  <- VolDead_i  + VolDead_inflow_i
VolFluid_i <- VolFluid_i + deathWaterRate_i * dt
Recompute VolCell_i and V_phys_i
```

- **Why this term exists:** In Step 21's causal execution order, physical interventions run in Step 4 — *after* Step 2 has already finished updating Markov volumes for `[t, t + dt]`. If we waited for the next step without updating volumes immediately, `VolCell_i` would drop while `VolDead_i` and `VolFluid_i` stayed stale, causing a one-step volume conservation leak and a false pressure drop at the start of the next step.
- **Why this math form:** Immediately transferring the exact pre-death cell volume into `VolDead_i` (fraction `gamma_debris`) plus `VolFluid_i` (fraction `1 - gamma_debris`) preserves `V_phys_i(t_int+) = V_phys_i(t_int-)` identically at the instant of ablation. Adding `TrueDeath_ablate_i,s` into `TrueDeath_i,s(t + dt, ablation_necrosis)` guarantees that the very next step's Step 1a fires a massive **in-situ vaccine** burst into `Prod_lysis` (Step 17c) and `Ag_tot` (Step 18a) — especially strong for cryoablation, where intact frozen-thawed tumor antigens carry high `w_imm(ablation_necrosis)` to prime systemic T cells!
- **Edge case:** Because `deathWaterRate_i * dt >= 0`, immediate post-ablation fluid release can never violate `VolFluid_min_i`; instead, it naturally creates localized post-ablation edema (`P_fluid_i` rise) as ruptured necrotic cells spill water.

**How the parts interact:** Contrasting Equations 20.1 and 20.2 reveals why surgery and ablation behave completely differently in combination with immunotherapy: surgery removes the mass cleanly without immune priming, whereas ablation leaves behind an avascular, slowly clearing necrotic depot that acts as a massive antigen-and-DAMP beacon (`Ag_tot`, `Prod_lysis`) capable of sparking systemic T-cell synergy with checkpoint inhibitors.

**Symbol Intuition Table (Shared Across Equation 20.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `TrueDeath_ablate_i,s` | A, C | Integer count of live cells killed in place inside box `i` at `t_int` | Converts live volume directly into `VolDead_i` + spilled water and feeds next step's `Prod_lysis` and `Ag_tot` |
| `ablation_necrosis` | B, C | Dedicated death-mode tag for thermal/cryo ablation | Carries high `sigma_lysis` and high `w_imm` (cryoablation in-situ vaccine priming) with low `gamma_debris` |
| `L_vasc_i`, `k_inf_i` | B | Local vascular hydraulic conductance and T-cell extravasation rate | Dropped toward `0` in lethal core (`f_int_i ~ 1`) to capture thermal/cryo microvascular collapse |
| `ECMamt_i` | B | Denatured collagen scaffold left standing inside the ablated core | Keeps solid packing and MRI-visible mass realistic while macrophages slowly clear `VolDead_i` |

---

#### Equation 20.3: Radiotherapy Oxygen Enhancement Ratio (OER) and State-Specific Effective Dose (`OER_factor_i`, `d_eff_i,s`)

```text
OER_factor_i(t_rad) = ( 1 + (OER_max - 1) * h_O2(t_rad, i) ) / OER_max
d_eff_i,s           = d_rad_i * OER_factor_i(t_rad) * s_rad(s)
```

**Core idea:** The exact same physical radiation dose (`d_rad_i` in Gy) does far more biological DNA damage to well-oxygenated dividing cells than to oxygen-starved or radioresistant cells, so we scale raw dose into a state- and oxygen-specific effective dose `d_eff_i,s` before computing lethality or DNA breaks.

**Why it is shaped this way:**
- **Why oxygen multiplies radiation (`OER_factor_i`):** Ionizing radiation creates free radicals on DNA; dissolved molecular oxygen chemically "fixes" (locks in) those breaks so they cannot immediately recombine. Hypoxic `Set_Np` cores lack oxygen, making them `2.5` to `3.0` times more radioresistant (`OER_max ~ 2.5-3.0`) than normoxic rim boxes.
- **Exact endpoint normalization of `(1 + (OER_max - 1) * h_O2) / OER_max`:**
  - *When `h_O2 = 1` (well-oxygenated normoxic box):* Numerator equals `1 + OER_max - 1 = OER_max`, dividing by `OER_max` gives `OER_factor_i = 1` cleanly (full standard radiosensitivity, matching normoxic lab calibration curves).
  - *When `h_O2 = 0` (severe anoxia in `Set_Np` core):* Numerator equals `1`, giving `OER_factor_i = 1 / OER_max` (exact `OER_max`-fold dose reduction — never dropping to `0` because direct-ionizing radiation hits still occur even in total absence of oxygen).
- **State radiosensitivity multiplier `s_rad(s) > 0`:** Encodes cell-cycle, clonal, and stemness radiosensitivity in one clean factor: highest in `phase = G2M` (condensed mitotic chromosomes are acutely fragile), intermediate in `G1`/`G0`, lowest in `phase = S` (homologous recombination rapidly repairs breaks), and lower for radioresistant mutant clones or stem-like states (`mat = 0`).

**Extreme-case checks:**
- *Zero beam dose (`d_rad_i = 0`, outside radiation field):* `d_eff_i,s = 0`, so both prompt kill and DNA jumps vanish identically.
- *Hypoxic sanctuary core (`h_O2 -> 0`) holding `S`-phase stem-like cells (small `s_rad(s)`):* `d_eff_i,s` shrinks sharply, creating realistic hypoxic/stem radioresistance until earlier fractions kill normoxic outer cells and allow oxygen to diffuse deeper (**reoxygenation**).

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `d_rad_i` | Physical radiation dose delivered to voxel `i` at fraction time `t_rad` (in Gy) | Directly scales `d_eff_i,s`; `0` outside the beam path |
| `OER_max` | Maximum Oxygen Enhancement Ratio (typically `2.5` to `3.0`) | Higher `OER_max` makes hypoxic `Set_Np` cores even more radioresistant (`1 / OER_max`) relative to normoxic tissue |
| `h_O2(t_rad, i)` | Local oxygen Hill response at the instant of irradiation (Step 7a / Step 9 Cat. 2) | Rising from `0` to `1` increases `OER_factor_i` linearly from `1 / OER_max` up to `1` |
| `s_rad(s)` | Intrinsic radiosensitivity multiplier of cell state `s` (`phase`, `clone`/`lineage`, `mat`) | Highest in `G2M`, lowest in `S` phase and stem/resistant clones; directly scales effective biological dose |
| `d_eff_i,s` | Oxygen- and state-adjusted effective biological dose (Gy-equivalent) | Feeds both the prompt Linear-Quadratic kill (Eq. 20.4A) and sub-lethal `dmg_DNA` jumps (Eq. 20.4B) |

---

#### Equation 20.4: Radiotherapy Prompt Linear-Quadratic Kill and Truncated-Poisson `dmg_DNA` Jumps

**Master equations:**

```text
Step 1 at t_rad — Prompt irreparable lethal hit (Linear-Quadratic term):
  p_lethal_i,s      = 1 - exp( -( alpha_rad(s) * d_eff_i,s + beta_rad(s) * d_eff_i,s^2 ) )
  TrueDeath_rad_i,s ~ Binomial( N_i,s(t_rad-), p_lethal_i,s )
  N_i,s_surv        = N_i,s(t_rad-) - TrueDeath_rad_i,s

Step 2 at t_rad — Sub-lethal upward dmg_DNA jump for survivors N_i,s_surv:
  mu_dna_i,s = lam_dna1(s) * d_eff_i,s + lam_dna2(s) * d_eff_i,s^2
  jump_max   = max_DNA - dmg_DNA(s)

  If jump_max = 0: all N_i,s_surv stay at dmg_DNA = max_DNA.
  If jump_max > 0:
    p_jump_i,s(jump_r)   = exp( -mu_dna_i,s ) * ( mu_dna_i,s^jump_r / jump_r! )   for jump_r = 0, ..., jump_max - 1
    p_jump_i,s(jump_max) = 1 - Sum over jump_r = 0 to (jump_max - 1) of p_jump_i,s(jump_r)

    ( J_rad_i,s,0, ..., J_rad_i,s,jump_max ) ~ Multinomial( N_i,s_surv, ( p_jump_i,s(0), ..., p_jump_i,s(jump_max) ) )
    Move each J_rad_i,s,jump_r into s_jump with dmg_DNA(s_jump) = dmg_DNA(s) + jump_r
    (update cellSize_i,s_jump simultaneously from pre-radiation cellSize_i,s(t_rad-)).
```

**High-level structure:** At each fraction `t_rad`, split radiation action cleanly into two sequential steps: first remove cells suffering immediate irreparable lethal damage via the classic Linear-Quadratic survival law (Part A), then push surviving cells upward along the discrete `dmg_DNA` axis using an exact truncated-Poisson jump distribution (Part B) so delayed death, repair, senescence, and chemoradiation synergy unfold naturally through the existing Markov chain between fractions (Part C).

##### Part A — Prompt Irreparable Linear-Quadratic Kill (`p_lethal_i,s`, `TrueDeath_rad_i,s`)

```text
p_lethal_i,s      = 1 - exp( -( alpha_rad(s) * d_eff_i,s + beta_rad(s) * d_eff_i,s^2 ) )
TrueDeath_rad_i,s ~ Binomial( N_i,s(t_rad-), p_lethal_i,s )
N_i,s_surv        = N_i,s(t_rad-) - TrueDeath_rad_i,s
```

- **Why this term exists:** A single ionizing radiation track can shatter both DNA strands at once (linear `alpha_rad * d_eff`), and two separate nearby sub-lethal breaks can interact into a lethal chromosomal aberration (quadratic `beta_rad * d_eff^2` — which grows rapidly at high single-fraction doses like SBRT).
- **Why this math form:**
  - *Poisson zero-hit survival `exp(-(alpha * d + beta * d^2))`:* This is the foundational Linear-Quadratic (LQ) model of clinical radiobiology, bounded strictly in `[0, 1)` for all doses `d_eff >= 0`.
  - *Joint calibration discipline (no double-counting):* Crucially, `alpha_rad(s)` and `beta_rad(s)` here govern **only** prompt, irreparable deaths occurring immediately at `t_rad` (fed into Steps 11, 17c, and 18a with `mode = rad_death`). Delayed clonogenic death (cells attempting mitosis with broken DNA and dying via mitotic catastrophe or apoptosis over the next 24–72 hours) is handled by Step 7's Markov chain after Part B's `dmg_DNA` jump — so total LQ kill across prompt + delayed pathways is calibrated jointly without counting the same cell death twice.
- **Edge case:** At low fraction doses (`d_eff` small), `beta_rad * d_eff^2` is tiny and linear `alpha_rad * d_eff` dominates; at high hypofractionated doses (`d_eff` large), the quadratic `d_eff^2` term dominates steeply.

##### Part B — Exact Truncated-Poisson `dmg_DNA` Jump for Survivors (`mu_dna_i,s`, `p_jump_i,s`)

```text
mu_dna_i,s           = lam_dna1(s) * d_eff_i,s + lam_dna2(s) * d_eff_i,s^2
jump_max             = max_DNA - dmg_DNA(s)
p_jump_i,s(jump_r)   = exp( -mu_dna_i,s ) * ( mu_dna_i,s^jump_r / jump_r! )   for jump_r = 0, ..., jump_max - 1
p_jump_i,s(jump_max) = 1 - Sum over jump_r = 0 to (jump_max - 1) of p_jump_i,s(jump_r)
```

- **Why this term exists:** Most cells hit by a standard `2 Gy` fraction do not die instantly on the treatment table — they survive the impulse carrying broken DNA, which pushes them upward into higher `dmg_DNA` states while keeping their `dmg_phys`, `phase`, `clone`/`lineage`, and `mat` unchanged.
- **Why this math form:**
  - *Expected break intensity `mu_dna_i,s`:* Mirrors the LQ track physics (`lam_dna1 * d_eff` for single-track breaks, optional `lam_dna2 * d_eff^2` for two-track breaks; set `lam_dna2 = 0` for a simpler linear rate).
  - *Why truncated-Poisson instead of an unbounded Poisson draw:* Discrete `dmg_DNA` caps at `max_DNA`, leaving maximum upward headroom `jump_max = max_DNA - dmg_DNA(s)`. Putting all tail probability `P(Poisson >= jump_max)` into the final bucket `p_jump_i,s(jump_max) = 1 - Sum_{r=0..jump_max-1} p_jump_i,s(r)` ensures every probability is strictly non-negative, the vector sums identically to `1`, and no cell ever jumps past `max_DNA`.
  - *Multinomial integer conservation:* Drawing `(J_rad_i,s,0, ..., J_rad_i,s,jump_max)` via Multinomial guarantees `Sum_{r} J_rad_i,s,r = N_i,s_surv` identically — every surviving cell lands in an exact valid integer state.
- **Edge case:** If a cell is already at maximum DNA damage (`dmg_DNA(s) = max_DNA`, so `jump_max = 0`), all `N_i,s_surv` stay cleanly at `max_DNA` without evaluating any sum.

##### Part C — Simultaneous Volume Conservation, Open Vessels, and the Emergent "4 R's" of Radiobiology

- **Simultaneous `cellSize_i,s_jump` update:** Because cells from `dmg_DNA = 0`, `1`, and `2` can all jump into `dmg_DNA = 2` at the exact same instant `t_rad`, computing the count-weighted average cell size simultaneously from pre-radiation `cellSize_i,s(t_rad-)` (including cells staying at `jump_r = 0`) ensures total cellular volume `VolCell_i` is conserved independently of loop order.
- **Why vessels stay open (unlike ablation in Eq. 20.2):** Standard fractionated doses (`~1.8-2.5 Gy`) do *not* collapse `Set_Nc` capillaries (`L_vasc_i` and `k_inf_i` remain intact; vascular injury only triggers optionally at ultra-high single-fraction SBRT `> 8-10 Gy`).
- **Four classic radiobiology phenomena that emerge automatically between fractions (zero extra equations needed):**
  1. **Repair (Fractionation advantage):** Between daily fractions, healthy margin cells (`Set_healthy`) repair `dmg_DNA -> dmg_DNA - 1` faster in Step 7 than repair-defective cancer clones.
  2. **Reoxygenation:** Early fractions kill normoxic outer cells, lowering `k_bind_O2` so arterial oxygen from intact `Set_Nc` vessels diffuses deeper into `Set_Np`, raising `OER_factor_i` for later fractions.
  3. **Redistribution:** Preferentially killing `G2M` cells and stalling damaged cells in cycle phases shifts surviving `S`-phase cells into sensitive phases before the next fraction.
  4. **Chemoradiation & Radio-immunotherapy synergy:** DNA-repair inhibitors (cisplatin, PARP inhibitors) slow `dmg_DNA` repair in Step 7, turning sub-lethal radiation jumps lethal, while `TrueDeath_rad_i,s` with high `w_imm(rad_death)` feeds `Ag_tot` (Step 18a) for systemic **abscopal** T-cell priming!

**How the parts interact:** Part A and Part B split immediate physical destruction from sub-lethal genomic damage cleanly, plugging radiotherapy straight into the exact same `dmg_DNA` Markov machinery used by DNA-damaging chemotherapy — so fractionation schedules, concurrent chemoradiation, and radiation-immunotherapy sequencing all interact through one unified biological engine.

**Symbol Intuition Table (Shared Across Equation 20.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `alpha_rad(s)`, `beta_rad(s)` | A | Single-track (`1/Gy`) and two-track (`1/Gy^2`) prompt lethal LQ parameters | Govern immediate death at `t_rad` only; higher `beta_rad / alpha_rad` makes high single-fraction doses much deadlier |
| `p_lethal_i,s`, `N_i,s_surv` | A, B | Prompt lethal kill probability and integer survivor count receiving `dmg_DNA` jumps | Larger `p_lethal_i,s` shifts killing from delayed Markov pathways to immediate `rad_death` |
| `lam_dna1(s)`, `lam_dna2(s)` | B | Linear and quadratic sub-lethal DNA-break intensity parameters | Higher values push more surviving cells into higher `dmg_DNA` states (causing arrest, senescence, or delayed death) |
| `mu_dna_i,s`, `jump_max` | B | Expected upward DNA-damage jumps and remaining headroom `max_DNA - dmg_DNA(s)` | Higher `mu_dna_i,s` shifts the truncated-Poisson distribution toward `jump_max`; `jump_max = 0` caps cells at `max_DNA` |
| `J_rad_i,s,jump_r` | B, C | Exact integer count of surviving state `s` cells jumping up by `jump_r` levels | Conserves `N_i,s_surv` identically; feeds simultaneous count-weighted `cellSize` conservation |

---

#### Equation 20.5: Local Immune Pool and Organ-at-Risk (OAR) Radiation Impulses

**Master equations:**

```text
1) Local continuous immune pools Pool_i in {Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX} inside box i:
   d_eff_i,Pool   = d_rad_i * OER_factor_i(t_rad)
   Pool_i(t_rad+) = Pool_i(t_rad-) * exp( -( alpha_rad_Pool * d_eff_i,Pool + beta_rad_Pool * d_eff_i,Pool^2 ) )

2) Slow or non-dividing healthy organs org in {heart, kidney, liver, nerves, lung, gut, neuro} (Step 15b):
   Dmg_org(t_rad+) = Dmg_org(t_rad-) + kap_rad_org * ( alpha_rad_org * d_rad_org + beta_rad_org * d_rad_org^2 )

3) Fast-renewing Friberg tissues u in {neutrophils, platelets, RBCs, lymphocytes, GI_mucosa, oral_mucosa} (Step 15a):
   Stem_u(t_rad+)  = Stem_u(t_rad-) * exp( -( alpha_rad_u * d_rad_u + beta_rad_u * d_rad_u^2 ) )
```

**High-level structure:** Radiation beams inevitably pass through local immune infiltrates inside the tumor (Part A) and nearby healthy Organs-at-Risk (Parts B and C), so each fraction applies a matching Linear-Quadratic impulse directly to those three host compartments without needing any separate toxicity subsystem.

##### Part A — Local Interphase Radiation Kill on Continuous Immune Pools (`Pool_i`)

```text
d_eff_i,Pool   = d_rad_i * OER_factor_i(t_rad)
Pool_i(t_rad+) = Pool_i(t_rad-) * exp( -( alpha_rad_Pool * d_eff_i,Pool + beta_rad_Pool * d_eff_i,Pool^2 ) )
```

- **Why this term exists:** Lymphocytes (both endogenous T cells `E_iA, E_iX` and engineered CAR-T cells `E_CAR_iA, E_CAR_iX`) are among the most radiosensitive cells in the human body — undergoing rapid interphase apoptosis even at modest doses — whereas tissue macrophages (`Mac_i`) are comparatively radioresistant.
- **Why this math form:** Multiplying each continuous ODE pool directly by its LQ survival fraction `exp(-(alpha * d_eff + beta * d_eff^2))` keeps every pool strictly non-negative and respects local oxygen (`OER_factor_i`). Assigning high `alpha_rad_Pool` to T/CAR-T pools and lower `alpha_rad_Pool` to `Mac_i` creates a vital clinical **radio-immunotherapy sequencing trade-off**: irradiating *before* CAR-T or T-cell peak infiltration primes antigens (`Ag_tot`) and lowers tumor burden without killing the incoming immune cells, whereas irradiating *during* peak local CAR-T infiltration wipes out local `E_CAR_iA` right inside the beam!
- **Edge case:** Setting `d_rad_i = 0` leaves `Pool_i(t_rad+) = Pool_i(t_rad-)` untouched.

##### Part B — Slow Organ-at-Risk (OAR) Linear-Quadratic Damage Impulse (`Dmg_org`)

```text
Dmg_org(t_rad+) = Dmg_org(t_rad-) + kap_rad_org * ( alpha_rad_org * d_rad_org + beta_rad_org * d_rad_org^2 )
```

- **Why this term exists:** In clinical radiation oncology, beams entering and exiting the body deposit collateral dose `d_rad_org` into nearby vital organs (heart, lungs, spinal nerves, liver, kidneys, gut) — creating late toxicities like radiation pneumonitis, pericarditis, or myelopathy that cap total allowable dose and fraction size.
- **Why this math form:** Adding the LQ damage impulse directly into Step 15b's existing `Dmg_org` state automatically delivers three classic clinical results at once:
  1. *LQ fractionation sparing of late-responding organs:* Slow/late-responding organs have small `alpha_rad_org / beta_rad_org` (large quadratic `beta_rad_org`), so splitting `60 Gy` into `30 x 2 Gy` fractions inflicts dramatically less `beta * d_rad_org^2` damage than `3 x 20 Gy`!
  2. *Inter-fraction repair:* Step 15b's existing `-k_rep_org * Dmg_org` term automatically governs organ recovery between daily fractions.
  3. *Cross-modality stacking:* Radiation heart/liver/kidney injury stacks directly on top of chemo, irAE, and CAR-T injury against the exact same `Dmg_org <= Dmg_org_max` safety ceiling (and slows PK clearance via Step 15c if liver or kidneys are irradiated).
- **Edge case:** If an organ lies outside the radiation beam (`d_rad_org = 0`), its damage jump is `0`.

##### Part C — Fast-Renewing Friberg Tissue Stem-Cell Depletion (`Stem_u`)

```text
Stem_u(t_rad+) = Stem_u(t_rad-) * exp( -( alpha_rad_u * d_rad_u + beta_rad_u * d_rad_u^2 ) )
```

- **Why this term exists:** Beams crossing active bone marrow (e.g., pelvic or spinal irradiation) or mucosal linings (`GI_mucosa`, `oral_mucosa` in head-and-neck or abdominal radiotherapy) acutely deplete dividing stem cells `Stem_u`, causing delayed drops in blood counts or severe mucositis days later.
- **Why this math form:** Applying the LQ survival multiplier directly to `Stem_u` (the top compartment of Step 15a's Friberg transit pipeline) automatically produces both the realistic clinical **maturation lag** (`MTT_u`) before mature functional counts `W_u` hit bottom and the homeostatic rebound `(W_u0 / W_u)^gamma_u` during recovery — while combining seamlessly with concurrent myelosuppressive chemotherapy against `W_u >= W_u_crit`.
- **Edge case:** If the beam misses a Friberg tissue (`d_rad_u = 0`), `Stem_u(t_rad+) = Stem_u(t_rad-)` unchanged.

**How the parts interact:** Parts A, B, and C close the full clinical radiation optimization problem: pushing voxel dose `d_rad_i` or fraction size higher kills more hypoxic tumor cells (Eq. 20.4), but simultaneously depletes infiltrating T/CAR-T cells (Part A), drives quadratic late-organ injury `beta_rad_org * d_rad_org^2` toward `Dmg_org_max` (Part B), and suppresses marrow/mucosa via `Stem_u` (Part C) — forcing realistic spatial beam shaping, daily fractionation, and careful timing relative to chemo and immunotherapy.

**Symbol Intuition Table (Shared Across Equation 20.5)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `alpha_rad_Pool`, `beta_rad_Pool` | A | LQ interphase radiation kill parameters for local `Mac`, T-cell, and CAR-T pools | High for radiosensitive T/CAR-T cells (penalizes radiating *during* peak infiltration); lower for macrophages |
| `d_rad_org`, `kap_rad_org` | B | Equivalent radiation dose to slow organ `org` (Gy) and injury scaling factor | Directly pushes `Dmg_org` toward `Dmg_org_max` and feeds liver/kidney PK clearance slowdown (Step 15c) |
| `alpha_rad_org`, `beta_rad_org` | B | Slow-organ LQ injury sensitivities (`alpha / beta` typically small, ~2–3 Gy) | Large `beta_rad_org` heavily penalizes large single fractions, driving daily fractionation sparing |
| `d_rad_u`, `alpha_rad_u`, `beta_rad_u` | C | Equivalent beam dose to Friberg tissue `u` and stem-cell LQ kill sensitivities | Drops `Stem_u` immediately at `t_rad+`, producing a delayed `W_u` nadir (`MTT_u` later) that stacks with chemo |

---

