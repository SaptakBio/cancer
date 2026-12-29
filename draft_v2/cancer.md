# Spatial Stochastic Model of a Solid Tumor Under Treatment
 
**Author:** Saptak Bhoumik  
**Email:** saptakbhoumik.acad@gmail.com

---

## Note on Originality

Each individual method used here is not new and not unique. The specific combination of these methods is my own work. And I hope it does bring something useful to the table.  

## Disclaimer on Parameter Count

This model has a very large number of parameters. I know this. I accept this risk on purpose. My reason is simple: this model is meant to be fitted for ONE patient, using lab experiments on that patient's own cells, and I expect that future technology will be able to run many of these experiments in parallel. If I limit the model too much right now, it would add little beyond existing work. Later, parameter sharing and sparsity rules can reduce the parameter count, and a sensitivity analysis will show which parameters matter most.

---

## Table of Contents

- [Overview](#overview)
  - [What Problem This Solves and Main Goals](#what-problem-this-solves-and-main-goals)
  - [Which Cancers This Model Covers](#which-cancers-this-model-covers)
  - [How the Whole Model Fits Together](#how-the-whole-model-fits-together)
- [Biology Primer](#biology-primer)
- [Step-by-Step Breakdown (No Maths)](#step-by-step-breakdown-no-maths)
- [Detailed Model Equations](#detailed-model-equations)
  - [Step 1: Tumor Shape Assumptions and Finding the Tumor Center](#step-1-tumor-shape-assumptions-and-finding-the-tumor-center)
  - [Step 2: Biopsy Sampling and Spatial Recording](#step-2-biopsy-sampling-and-spatial-recording)
  - [Step 3: Estimating Initial Cell Counts](#step-3-estimating-initial-cell-counts)
  - [Step 4: Fixed 3D Grid and Time-0 Initialization](#step-4-fixed-3d-grid-and-time-0-initialization)
  - [Step 5: Cell States](#step-5-cell-states)
  - [Step 6: Cell Fate as a Three-Stage Markov Chain](#step-6-cell-fate-as-a-three-stage-markov-chain)
  - [Step 7: Hazard Rates and Single-Step Transition Probabilities](#step-7-hazard-rates-and-single-step-transition-probabilities)
  - [Step 8: Fast Cell Counting with Multinomial Draws](#step-8-fast-cell-counting-with-multinomial-draws)
  - [Step 9: Drug and Substance Transport (PK)](#step-9-drug-and-substance-transport-pk)
  - [Step 10: Direct Intratumoral Injection](#step-10-direct-intratumoral-injection)
  - [Step 11: Tissue Volume Bookkeeping, Cell Swelling, and Debris Clearance](#step-11-tissue-volume-bookkeeping-cell-swelling-and-debris-clearance)
  - [Step 12: Mechanical Crowding, Solid Pressure, and Cell Migration](#step-12-mechanical-crowding-solid-pressure-and-cell-migration)
  - [Step 13: Interstitial Fluid Pressure, Fluid Exchange, and Flux Limiter](#step-13-interstitial-fluid-pressure-fluid-exchange-and-flux-limiter)
  - [Step 14: Adaptive 3D Grid (Octree Split and Merge)](#step-14-adaptive-3d-grid-octree-split-and-merge)
  - [Step 15: Systemic Organ Toxicity and Clearance Feedback](#step-15-systemic-organ-toxicity-and-clearance-feedback)
  - [Step 16: Cytokine Release Syndrome (CRS) and Rescue Drugs](#step-16-cytokine-release-syndrome-crs-and-rescue-drugs)
  - [Step 17: Active Drug Metabolites and Cellular Byproducts](#step-17-active-drug-metabolites-and-cellular-byproducts)
  - [Step 18: Endogenous Adaptive Immune System (T Cells)](#step-18-endogenous-adaptive-immune-system-t-cells)
  - [Step 19: Engineered CAR-T Cells](#step-19-engineered-car-t-cells)
  - [Step 20: Physical Interventions (Surgery, Ablation, and Radiotherapy)](#step-20-physical-interventions-surgery-ablation-and-radiotherapy)
  - [Step 21: Order of Calculations Inside One Time Step](#step-21-order-of-calculations-inside-one-time-step)
- [Parameter Overview](#parameter-overview)
- [What Is Not Finished Yet (Planned Work)](#what-is-not-finished-yet-planned-work)
- [Known Limits and Simplifications](#known-limits-and-simplifications)
- [Master Symbol Table](#master-symbol-table)
- [Short Glossary of Biology Words](#short-glossary-of-biology-words)

---

## Overview

### What Problem This Solves and Main Goals

A solid tumor is not a uniform bag of identical cells. Different parts of the same tumor receive different amounts of blood, oxygen, and drug. Different regions also contain different mutated cell groups (clones), some of which resist chemotherapy or hide from the immune system. At the same time, strong doses of drugs harm healthy organs like bone marrow, heart, liver, and kidneys.

Most simple tumor models treat the whole tumor as one well-mixed number, so they miss local pockets where resistant cells hide. On the other hand, models that simulate every single cell as a separate computer object become too slow for real human tumors, which hold billions of cells.

This project builds a hybrid spatial stochastic model for one patient. Instead of tracking individual cells in 3D space, we divide the tumor and a surrounding margin of healthy tissue into fixed 3D boxes (voxels). Inside each box, we track exact cell counts across states using fast probability draws, while coupling all boxes to blood flow, drug diffusion, physical tissue pressure, organ toxicity, and immune attack.

The four main goals of this simulation framework are:

1. **Reduce drug dose and side effects:** Find lower drug amounts that still control or shrink the tumor while keeping healthy organs safe.
2. **Optimize treatment schedules:** Choose when to give drugs, injections, immunotherapy, radiotherapy, or surgery to maximize tumor control and minimize harm to healthy tissue.
3. **Understand tumor dynamics:** Study how spatial drug penetration, tissue pressure, cell damage, mutations, and immune responses interact over time.
4. **Predict and compare treatments for one patient:** Test different treatment mixes and sequences for a specific patient's tumor profile before choosing a strategy.

*(Note: A fifth long-term goal is to update the model dynamically as new scans and blood tests arrive during treatment. That online update layer is listed in the planned work section.)*

### Which Cancers This Model Covers

- **Works for:** Localized, well-defined solid tumor masses that have a clear 3D boundary on MRI or CT scans and can be sampled with biopsies. This includes most carcinomas (cancers of organ linings such as breast, lung, liver, kidney, colorectal, pancreatic, and prostate masses) as well as other well-defined solid masses such as localized soft-tissue sarcomas and localized melanoma tumors.
- **Does NOT cover (without extra modules):** Blood cancers (leukemia, lymphoma, multiple myeloma), widely spread multi-site metastatic disease, diffuse cancers with no clear boundary on scans, or primary brain tumors (which would need a separate blood-brain barrier transport model in the drug transport layer).

### How the Whole Model Fits Together

```text
+-----------------------------------------------------------------------+
|  INITIALIZATION AT TIME t = 0 (Steps 1 to 4)                          |
|  MRI/CT scans + Radial/Chord biopsies -> Imaging-Guided Co-kriging    |
|  -> Initial 3D fixed grid of cell counts, clones, and tissue volumes  |
+-----------------------------------+-----------------------------------+
                                    |
                                    v
+=======================================================================+
|                MAIN SIMULATION LOOP (Step t -> t + dt)                |
|                                                                       |
|  1. SYSTEMIC BODY & TRANSPORT LAYER (Steps 9, 10, 15, 16, 17, 18, 19) |
|     - Drug/metabolite flow between blood, peripheral body, and boxes  |
|     - Oxygen, nutrients, MMP enzymes, metabolic acid, lysis signals   |
|     - Systemic toxicity (bone marrow Friberg, organs, CRS + rescue)   |
|     - Immune pools (macrophages, endogenous T cells, CAR-T cells)     |
|                                   |                                   |
|                                   v                                   |
|  2. LOCAL CELL FATE LAYER (Steps 5, 6, 7, 8)                          |
|     - Local concentrations + crowding + immune ratio -> Hazard rates  |
|     - 3-stage Markov probabilities -> Fast Multinomial count draws    |
|     - Updates live cell states, births, deaths, and death modes       |
|                                   |                                   |
|                                   v                                   |
|  3. TISSUE VOLUME, MECHANICS & SPATIAL LAYER (Steps 11, 12, 13, 14)   |
|     - Cell swelling, mitosis/death water shifts, ECM, debris cleanup  |
|     - Solid pressure pushes cells; fluid pressure drives Darcy flow   |
|     - Active cell crawling + pressure pushing between neighbor boxes  |
|     - Adaptive octree grid: split steep fronts, merge flat regions    |
|                                   |                                   |
|                                   v                                   |
|  4. DISCRETE PHYSICAL INTERVENTIONS AT SCHEDULED TIMES (Step 20)      |
|     - Surgery (excision), local ablation, or fractionated radiation   |
+=======================================================================+
``` 

---

## Biology Primer

This section explains the main biology ideas in simple words for readers without a biology background. It is not a complete biology textbook, but it should help you understand the model. I do not have a biology background so even for me it is useful

- **Tumor and carcinoma:** A tumor is an abnormal lump of cells that grows when normal growth controls break. A carcinoma is a solid tumor that starts in the lining of an organ (like breast, lung, or colon).
- **Biopsy:** A small physical sample of tissue removed from the tumor with a needle so a lab can inspect the cells and DNA under a microscope or sequencer.
- **Perfusion and hypoxia:** Perfusion means blood flow through tissue. Think of blood vessels as water pipes feeding a field. Well-perfused areas sit near working pipes and get plenty of oxygen and drugs. Poorly perfused areas sit far from working pipes, have very little oxygen (called **hypoxia**), and receive much less drug.
- **Extracellular matrix (ECM) and MMP:** Cells do not float in empty air. They sit inside a wet protein scaffold (like collagen fibers) called the **extracellular matrix (ECM)**. Think of ECM as a sponge-like web holding bricks together. Some cells secrete enzymes called **MMPs** (matrix metalloproteinases) that chew through this web so tumor cells can push or crawl outward.
- **Interstitial fluid and lymphatics:** The water filling the tiny spaces between cells and ECM fibers is **interstitial fluid**. Excess fluid normally drains out through tiny waste pipes called **lymphatic vessels**. Inside a tumor core, those drain pipes are often crushed, causing high fluid pressure.
- **Cell cycle:** A dividing cell goes through ordered stages, like a factory assembly line:
  - `G0` (quiescent): resting, parked outside the active cycle.
  - `G1`: growing and checking if conditions are safe to divide.
  - `S`: copying its DNA.
  - `G2M`: final checks and splitting into two daughter cells (mitosis).
  - Many drugs only attack cells in specific stages (for example, `S` or `G2M`), so resting `G0` cells often survive.
- **Maturity and stem-like cells:** Cells in tissue sit on a ladder from immature stem-like cells (which can self-renew many times and often resist drugs) to mature differentiated cells (specialized workers that rarely divide). Cancer cells can sometimes slide backward down this ladder under stress (plasticity).
- **Clone and mutation:** A mutation is a permanent change in a cell's DNA. A group of cancer cells that share the same set of mutations is called a **clone**. One clone may resist Drug A while another clone resists immune attack.
- **Senescence and SASP:** A damaged cell can permanently lock its brakes so it never divides again, without dying right away. This permanent retirement is **senescence**. Even though senescent cells stop dividing, they release chemical warning signals called **SASP** that can irritate nearby tissue or change how neighbor cells react to drugs.
- **Apoptosis vs. necrosis:** Cells die in different ways. **Apoptosis** is neat, planned self-destruction where the cell shrinks and packages its remains cleanly (quiet death). **Necrosis** is messy death where the cell swells and bursts open, dumping toxic inner contents and alarm signals (**DAMPs**) into the space around it. A dead center of a tumor is called a **necrotic core**.
- **Pharmacokinetics (PK) and Pharmacodynamics (PD):** PK describes what the body does to a drug (how it moves through blood, enters tissue, turns into byproducts called **metabolites**, and gets cleared by liver or kidneys). PD describes what the drug does to cells (how local drug concentration changes cell death, damage, or division rates).
- **Hazard rate:** The instantaneous rate at which an event (like cell death or division) happens per unit time, given the cell has not changed yet. Think of it as the ticking speed of a random alarm clock.
- **Immune system (macrophages, T cells, checkpoints, CAR-T, CRS):**
  - **Macrophages** are cleanup cells (like garbage trucks) that eat dead cell debris and show pieces of dead tumor cells (**antigens**) to alert the rest of the immune system.
  - **T cells** are adaptive hunter cells that learn to recognize tumor antigens and kill matching cancer cells. Under heavy stress, hypoxia, or tumor "stop" signals (called **checkpoints** like PD-L1), T cells get tired and stop fighting (**exhaustion**). **Checkpoint inhibitor** drugs (anti-PD-1, anti-CTLA-4) block these stop signals so T cells keep fighting.
  - **CAR-T cells** are a patient's own T cells genetically engineered in a lab to recognize a specific target marker on cancer cells, then infused back into the blood or injected into the tumor.
  - **Cytokine Release Syndrome (CRS)** is a dangerous body-wide inflammatory storm that can happen when many CAR-T cells activate at once and trigger macrophages to flood the blood with inflammatory signals (like IL-6). Rescue drugs like **tocilizumab** (blocks IL-6 receptors) and **dexamethasone** (a steroid) calm this storm down.
- **Myelosuppression:** Chemotherapy harms fast-dividing stem cells in the bone marrow. Because mature white blood cells take days to grow from stem cells, blood counts drop to a low point 1 to 2 weeks after a chemo dose, which limits how much drug a doctor can safely give.

---

## Step-by-Step Breakdown (No Maths)

1. **Tumor shape and center:** We treat the tumor as one localized 3D solid mass with a clear boundary on imaging, surrounded by a buffer of healthy tissue. We locate the least-perfused (most oxygen-poor or dead) spot as the tumor center to serve as a geometric reference landmark for biopsy sampling.
2. **Biopsy sampling:** Because cell types are spread unevenly across the tumor, we take multiple biopsies along a chord (straight line across the mass) or radially (from center to outer rim). We record the exact 3D coordinates of every sample along with the live cancer and non-cancer cells found there.
3. **Counting cells:** Using MRI or CT scans, we subtract non-cellular structural regions to estimate the cellular volume of the mass, and combine this with cell counts per unit volume from the biopsy samples to estimate total cells and cancer cells. We plan to compare a simple whole-tumor scaling estimate against summing across spatial grid boxes.
4. **Fixed 3D grid and time-0 initialization:** We overlay a fixed 3D grid of cuboidal boxes (like 3D MRI pixels) covering both the tumor and a healthy tissue margin. For boxes that were not directly biopsied, we populate initial cell counts and clone mixes at time zero using Imaging-Guided Co-kriging, which combines biopsy locations with 3D imaging maps.
5. **Cell states:** Each live cancer cell is labeled by five traits: its DNA damage level, its physical (membrane/organelle) damage level, its cell-cycle phase (resting, growing, copying DNA, dividing, or permanently senescent), its genetic clone, and its maturity level. Resident healthy cells use the same structure without malignant mutations or backward dedifferentiation.
6. **Three-stage cell fate:** In each time step, a cell's fate is split cleanly into three stages using the chain rule of probability. Stage 1 picks what general event happens (nothing changes, damage changes, cycle phase changes, maturity changes, genetic mutation, division into two daughters, or death). Stage 2 picks the next phase, maturity, new clone, daughter clone pair, or death type. Stage 3 picks the resulting damage levels after mutation or division.
7. **Hazard rates and transition probabilities:** Each Stage 1 event has a continuous-time hazard rate driven by local drug, nutrient, and microenvironment concentrations through smooth saturating Hill curves, allowing baseline scaling, direct drug-induced pathways, and two-way drug synergy or antagonism. Integrating these hazards over a small time step gives Stage 1 probabilities, while normalized instantaneous weights averaged over the event time give Stage 2 and Stage 3 probabilities.
8. **Fast cell counting:** Instead of simulating billions of cells one by one, we group identical cells in each box and draw how many take each transition in one step using Multinomial probability distributions. From these counts we track exact births, deaths, state inflows, and state outflows, and we can use either random draws or exact expectations.
9. **Drug and substance transport (PK):** We track concentrations of drugs, oxygen, nutrients, and locally produced molecules across the whole body and every tumor box. Well-perfused tumor boxes equilibrate quickly with central blood, poorly perfused boxes exchange slowly by neighbor-to-neighbor diffusion and fluid drag, oxygen and nutrients stay fixed at normal blood levels in well-perfused regions, and tumor-made molecules are tracked locally everywhere with blood washout.
10. **Direct intratumoral injection:** When a drug or immunotherapy is injected directly into the tumor instead of into a vein, we inject mass as a local source spread over the needle track boxes. Those depot boxes temporarily run their own local transport equations even if they are well-perfused, while returning washout mass to blood so total drug is strictly conserved.
11. **Tissue volume, cell swelling, and debris clearance:** Every fixed box tracks the exact physical volume of five mutually exclusive parts: live cells, hydrated ECM scaffold, free interstitial fluid, uncleared dead cell debris, and other acellular space like vessel lumens. Cells can swell or shrink over time in response to drugs by exchanging water with the free fluid, dividing cells draw water from the fluid, dying cells split into residual debris plus released water, and macrophages clear dead debris.
12. **Crowding, solid pressure, and cell migration:** When the solid parts inside a box get crowded, mechanical contact inhibition slows down cell-cycle entry and division. When solid packing rises past a stress-free level, solid pressure builds up and physically pushes cells into lower-pressure neighbor boxes, working alongside active cell crawling guided by space, ECM thickness, and chemical gradients.
13. **Interstitial fluid pressure and exchange:** When total physical volume inside a box exceeds its fixed box size, fluid pressure rises and drives water out through capillaries, lymphatic vessels, and porous neighbor faces; when debris clears and volume drops, fluid flows back in. A symmetric outflow limiter guarantees fluid never goes below its physical minimum while conserving water across every shared face.
14. **Adaptive 3D grid (split and merge):** Because boxes stay fixed in space, we adjust resolution where needed. Where cell types, packing, or drug levels change sharply across neighbors (or where cancer invades a coarse healthy margin or a needle depot forms), we split one cube cleanly into 8 smaller sub-cubes using neighbor gradients. Where 8 sibling sub-cubes become uniform again, we merge them back into 1 cube while preserving exact cell counts, volumes, and drug mass.
15. **Systemic organ toxicity and clearance feedback:** Blood drug levels drive two kinds of healthy-organ harm. Fast-renewing tissues like bone marrow and gut lining follow a maturation pipeline (Friberg model) that captures delayed count drops and rebound. Slow or non-dividing organs like heart, liver, kidneys, nerves, lungs, and brain accumulate direct injury from chemo, immune side effects, and CAR-T off-tumor attack, and liver or kidney injury slows down drug clearance from the blood.
16. **Cytokine Release Syndrome and rescue drugs:** When CAR-T cells engage tumor targets and activate macrophages, they release systemic inflammatory cytokines into the blood. We track this storm, its suppression by steroids, and its receptor blockade by tocilizumab, feeding the remaining active storm level into bone marrow suppression and brain/organ injury constraints.
17. **Active drug metabolites and cellular byproducts:** Chemically inactive waste is ignored because elimination rates already handle it. Active or toxic drug metabolites are coupled directly to parent drug breakdown (in blood for liver-activated drugs, or locally in boxes for hypoxia-activated prodrugs). Living cells also produce metabolic acid (stronger under low oxygen), while dying necrotic cells and senescent cells release a lumped lysis and SASP signal.
18. **Endogenous adaptive immune system (T cells):** Dying immunogenic tumor cells release antigens that expand a systemic pool of tumor-reactive T cells in the blood (boosted by macrophages, vaccines, or checkpoint drugs, and suppressed by bone marrow loss or lymphotoxic chemo). T cells enter boxes from blood (blocked by dense ECM, attracted by lysis signals), get exhausted by tumor checkpoints, hypoxia, and acid, and kill tumor cells based on the local T-cell-to-cancer ratio and clone visibility.
19. **Engineered CAR-T cells:** CAR-T cells can be infused into blood or injected straight into the tumor. They share the blood expansion niche with natural T cells (so pre-CAR-T chemo boosts expansion), form long-lived memory cells, face ECM and fluid-pressure barriers when entering from blood, multiply locally when meeting target-bearing tumor cells, kill target clones, and trigger secondary natural T-cell priming as tumor cells break open.
20. **Physical interventions (surgery, ablation, radiotherapy):** Discrete physical treatments act as sudden operators at scheduled times. Surgery removes a chosen fraction of tissue in targeted boxes and handles the cavity or stitched margin. Local ablation (freezing or heating) kills cells in place, collapses local blood vessels, and releases necrotic debris and immune signals. Fractionated radiotherapy applies oxygen- and cycle-dependent DNA damage jumps and prompt lethal hits across repeated daily doses, letting healthy cells repair faster between fractions.
21. **Order of calculations inside one time step:** Every discrete step runs in a strict sequence to prevent circular math: first compute mechanical crowding, solid and fluid pressures, and capped fluid fluxes from current box volumes; second evolve the linear drug and substance transport ODEs, followed by the jointly coupled organ toxicity, immune, and CRS ODEs; third run local cell Markov transitions and update debris, ECM, cell swelling, and fluid volume; fourth move cells between boxes by crawling and pressure pushing and update box volumes; finally apply any scheduled physical interventions, octree split/merge updates, and healthy-margin buffer checks.


---

## Detailed Model Equations

### Step 1: Tumor Shape Assumptions and Finding the Tumor Center

**1. What this step does**

This step defines the 3D domain of the model and identifies a single geometric reference center inside the tumor for guiding initial biopsy sampling.

**2. The equations**

We model one localized, well-defined solid tumor mass surrounded by a buffer region of healthy tissue. Let `D_domain` be the 3D spatial region covered by the simulation, and let `D_tumor(0)` be the initial 3D tumor region segmented from MRI or CT imaging at time `t = 0`:

```text
D_domain = D_tumor(0) U D_margin(0)
```

where `D_margin(0)` is the surrounding healthy-tissue buffer layer.

The geometric reference center of the tumor `x_center` is defined as the point inside `D_tumor(0)` with the lowest measured blood perfusion (typically the most oxygen-poor or necrotic core):

```text
x_center = argmin over x in D_tumor(0) of Perfusion_scan(x)
```

**3. Intuition**

A solid tumor usually has better blood supply near its outer edge and poor blood supply near its interior. Finding the spot with the lowest blood flow on a scan gives us a clear landmark (`x_center`), confirmed by pathology when biopsies show the lowest viable cell count and highest dead tissue there. Note that blood flow and extracellular scaffolding are NOT assumed to be uniform across the tumor in the final model; `x_center` is used purely as a spatial anchor for biopsy planning in Step 2.

**4. Symbol list for Step 1**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `D_domain` | Full 3D simulated spatial domain (tumor plus healthy margin) | 3D region in `R^3` |
| `D_tumor(0)` | Initial 3D tumor mass region segmented from imaging at `t = 0` | 3D region in `R^3` |
| `D_margin(0)` | Initial surrounding healthy-tissue buffer region at `t = 0` | 3D region in `R^3` |
| `x` | 3D position vector `(x1, x2, x3)` inside the domain | length (e.g., mm) |
| `Perfusion_scan(x)` | Blood perfusion intensity at position `x` from MRI or CT scan | >= 0 |
| `x_center` | Reference center of the tumor (lowest perfusion point) | 3D point in `D_tumor(0)` |

---

### Step 2: Biopsy Sampling and Spatial Recording

**1. What this step does**

This step defines how physical tissue samples are taken from the tumor at time `t = 0` and what spatial and cellular data are recorded from each sample.

**2. The equations**

Because cell types are not spread evenly through the tumor, we take `n_biop` small biopsy samples (`b = 1, 2, ..., n_biop`) using either **chord sampling** (regular points along straight lines passing through the mass) or **radial sampling** (regular points from `x_center` outward to the tumor edge). Full 3D grid biopsy sampling is ignored because it is too invasive in real clinical practice.

For each biopsy sample `b`, we record a spatially tagged data tuple:

```text
Biop_b = (x_coord_b, V_cell_b, { N_b,s : s in Set_live }, VolDead_b, VolECM_b)
```

Total live cells and live cancer cells across all biopsy samples are:

```text
V_cell_biop   = Sum over b = 1 to n_biop of V_cell_b
N_biop_all    = Sum over b = 1 to n_biop of (Sum over s in Set_live of N_b,s)
N_biop_cancer = Sum over b = 1 to n_biop of (Sum over s in Set_cancer of N_b,s)
```

**3. Intuition**

Recording the exact 3D coordinate `x_coord_b` alongside the cell counts is essential. Finding 500 resistant cells near the well-perfused rim has a very different meaning from finding 500 resistant cells buried in the oxygen-poor core. Dead necrotic tissue is recorded separately (`VolDead_b`) and never mixed into live cell counts. Comparing chord sampling against radial sampling is part of the planned error analysis.

**4. Symbol list for Step 2**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `b` | Index of an individual biopsy sample | `1, 2, ..., n_biop` |
| `n_biop` | Total number of biopsy samples collected at `t = 0` | positive integer |
| `Biop_b` | Full recorded data tuple for biopsy sample `b` | tuple |
| `x_coord_b` | 3D spatial coordinate of biopsy sample `b` | 3D point in `D_tumor(0)` |
| `V_cell_b` | Usable cellular volume of biopsy `b` (excluding scaffolding, fat, dead tissue) | volume (e.g., mm^3) |
| `N_b,s` | Count of live cells of state `s` measured in biopsy `b` | integer >= 0 |
| `VolDead_b` | Volume of dead necrotic debris measured in biopsy `b` | volume >= 0 |
| `VolECM_b` | Volume of extracellular matrix scaffolding measured in biopsy `b` | volume >= 0 |
| `V_cell_biop` | Combined cellular volume across all biopsy samples | volume > 0 |
| `N_biop_all` | Total live cells (cancer plus non-cancer) counted across all biopsies | integer >= 0 |
| `N_biop_cancer` | Total live cancer cells counted across all biopsies | integer >= 0 |

---

### Step 3: Estimating Initial Cell Counts

**1. What this step does**

This step combines whole-tumor imaging volume with biopsy cell density to estimate initial total cells and cancer cells, and sets up two estimators (global vs. grid-summed) to be compared mathematically.

**2. The equations**

From MRI or CT scans at `t = 0`, we remove non-cellular scaffolding, fat, and necrotic regions to obtain the total cellular volume of the tumor mass `V_cell_tumor` and the cellular volume `V_cell_i0` inside each tumor grid box `i`.

**Estimator 1 (Global scaling estimator):**

```text
N_est_all_global    = V_cell_tumor * (N_biop_all / V_cell_biop)
N_est_cancer_global = V_cell_tumor * (N_biop_cancer / V_cell_biop)
```

**Estimator 2 (Grid-summed estimator):**

Let `Set_grid_tumor` be the set of grid boxes inside `D_tumor(0)`. For any box `i` directly covered by a biopsy sample, we use the directly measured biopsy counts `N_tot_i(0)` and `N_cancer_i(0)`. For any unsampled box `i`, we estimate local counts either by simple density scaling (`V_cell_i0 * (N_biop_all / V_cell_biop)`) as a baseline or by spatial interpolation (Step 4). Summing across all tumor boxes gives:

```text
N_est_all_grid    = Sum over i in Set_grid_tumor of N_tot_i(0)
N_est_cancer_grid = Sum over i in Set_grid_tumor of N_cancer_i(0)
```

At any time `t`, total resident non-cancer cells and total cancer cells in box `i` satisfy:

```text
N_healthy_i(t) = N_tot_i(t) - N_cancer_i(t)
```

**3. Intuition**

MRI scans can separate structural fat or dead cores from live tissue, but they cannot distinguish individual cancer cells from resident healthy stromal cells. Biopsies tell us how many cells sit in each cubic millimeter and what fraction of them are cancer cells. Comparing the simple global estimator (`N_est_cancer_global`) against the spatially resolved grid-summed estimator (`N_est_cancer_grid`) will tell us how much accuracy spatial heterogeneity adds.

**4. Symbol list for Step 3**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `V_cell_tumor` | Total cellular volume of the tumor mass from imaging at `t = 0` | volume > 0 |
| `V_cell_i0` | Initial cellular volume of grid box `i` from imaging at `t = 0` | volume >= 0 |
| `Set_grid_tumor` | Set of active grid boxes lying inside the tumor at `t = 0` | finite set of indices |
| `N_est_all_global` | Global scaling estimate of total initial live cells in the tumor | >= 0 |
| `N_est_cancer_global` | Global scaling estimate of total initial cancer cells in the tumor | >= 0 |
| `N_est_all_grid` | Grid-summed estimate of total initial live cells in the tumor | >= 0 |
| `N_est_cancer_grid` | Grid-summed estimate of total initial cancer cells in the tumor | >= 0 |
| `N_tot_i(t)` | Total integer live cells (cancer plus resident healthy) in box `i` at time `t` | integer >= 0 |
| `N_cancer_i(t)` | Total integer live cancer cells in box `i` at time `t` | integer >= 0 |
| `N_healthy_i(t)` | Total integer live resident non-cancer cells in box `i` at time `t` | integer >= 0 |

**5. Tiny example**

Suppose the tumor cellular volume on MRI is `V_cell_tumor = 1000 mm^3`. Biopsies cover `V_cell_biop = 10 mm^3` and contain `N_biop_all = 1,000,000` live cells, of which `N_biop_cancer = 700,000` are cancer cells. Then `N_est_all_global = 1000 * (1,000,000 / 10) = 100,000,000` total live cells and `N_est_cancer_global = 70,000,000` cancer cells. 

**6. On which estimator to use**

Always use estimator 2 (grid-summed) for the simulation because it preserves spatial heterogeneity. Estimator 1 (global scaling) is only used for comparison and error analysis.

---

### Step 4: Fixed 3D Grid and Time-0 Initialization

**1. What this step does**

This step divides the 3D tumor and healthy-tissue margin into fixed cuboidal boxes (voxels) and populates all unsampled boxes at time `t = 0` using Imaging-Guided Co-kriging.

**2. The equations**

We partition `D_domain` into fixed, non-overlapping cuboidal grid boxes `i in Set_grid_active(t)` (like 3D pixels in an MRI scan). If the expanding tumor approaches the outer edge of `D_domain`, new healthy-margin boxes are appended to keep a constant healthy buffer.

Each active grid box `i` acts as a spatial agent represented by:

```text
G_i(t) = (Omega_i, V_geom_i, V_phys_i(t), N_vec_i(t), C_vec_i(t), Nbr_i(t))
```

where the integer cell-count vector inside box `i` is:

```text
N_vec_i(t) = ( N_i,s(t) : s in Set_live )
```

and the local chemical concentration vector is:

```text
C_vec_i(t) = ( C_q(t, i) : q in Set_sub )
```

Because biopsies only sample a small subset of boxes, we populate every unsampled box `i` at `t = 0` using **Imaging-Guided Co-kriging** (a spatial statistical interpolation method that combines spatially tagged biopsy measurements `Biop_data = {Biop_1, ..., Biop_n_biop}` with dense 3D MRI/CT imaging covariates `Img_i`, such as perfusion and tissue density, at box center `x_box_i`):

```text
(N_tot_i(0), p_init_i) = CoKriging(x_box_i, Img_i, Biop_data)     (black box in this draft)

N_i,s(0) = Round( N_tot_i(0) * p_init_i,s )   for all s in Set_live

Recompute exact integer totals after rounding:
N_cancer_i(0)  = Sum over s in Set_cancer of N_i,s(0)
N_healthy_i(0) = Sum over s in Set_healthy of N_i,s(0)
N_tot_i(0)     = N_cancer_i(0) + N_healthy_i(0)

Initial lagged death counts at t = 0:
TrueDeath_i,s(0, mode) = 0     for all i, s, and mode
```

with compositional constraints enforced so predicted state fractions stay valid in every box:

```text
p_init_i,s >= 0   for all s in Set_live
Sum over s in Set_live of p_init_i,s = 1
```

For boxes directly covered by a biopsy sample, measured biopsy counts are used directly.

**3. Intuition**

Boxes closer to each other and sharing similar blood perfusion on MRI tend to have similar cell populations. Using Imaging-Guided Co-kriging uses both physical proximity and scan features to reconstruct the full 3D initial tumor map at `t = 0`. Using compositional handling ensures interpolated clone fractions never become negative and always sum to 1. In this draft, `CoKriging(...)` is treated as a black box; its exact covariance formulas and error bounds are planned work.

Every box `i` is chosen small enough that cell locations inside a single box do not matter (well-mixed within one box, heterogeneous across different boxes). Because boxes stay fixed in space, `Omega_i` and `V_geom_i` never stretch or shrink; they only change when we intentionally split or merge boxes in Step 14.

**4. Symbol list for Step 4**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `Set_grid_active(t)` | Set of all currently active leaf grid box indices at time `t` | finite set of indices |
| `G_i(t)` | Complete state tuple of grid box `i` at time `t` | tuple |
| `Omega_i` | Fixed 3D spatial boundary and position of box `i` | 3D cuboidal box |
| `x_box_i` | 3D center coordinate of box `i` | 3D point in `D_domain` |
| `V_geom_i` | Fixed geometric volume of box `i` | volume > 0 |
| `V_phys_i(t)` | Actual physical volume of tissue contents inside box `i` at time `t` | volume >= 0 |
| `N_vec_i(t)` | Vector of integer live cell counts across all states in box `i` | vector of integers >= 0 |
| `N_i,s(t)` | Integer count of live cells in state `s` inside box `i` at time `t` | integer >= 0 |
| `C_vec_i(t)` | Vector of local concentrations of all modeled substances in box `i` | vector of values >= 0 |
| `Nbr_i(t)` | Set of active boxes sharing a face with box `i` at time `t` | subset of `Set_grid_active(t)` |
| `Img_i` | Vector of MRI/CT imaging features (e.g., perfusion, density) in box `i` | real vector |
| `Biop_data` | Full collection of spatially tagged biopsy records `{Biop_1, ..., Biop_n_biop}` | set of tuples |
| `p_init_i,s` | Interpolated initial fraction of live cells in state `s` inside box `i` | `[0, 1]` |

---

### Step 5: Cell States

**1. What this step does**

This step defines the discrete state space for live cancer cells, live resident healthy cells, death outcomes, and valid daughter-cell pairs produced by cell division.

**2. The equations**

Each live cancer cell belongs to a discrete state `s` in `Set_cancer`, defined by a 5-tuple:

```text
s = (dmg_DNA, dmg_phys, phase, clone, mat)   in Set_cancer
```

where:

```text
dmg_DNA  in {0, 1, ..., max_DNA}        (DNA / genomic damage level)
dmg_phys in {0, 1, ..., max_phys}       (physical / membrane / organelle damage level)
phase    in {G0, G1, S, G2M, sen}       (cell-cycle phase; sen = irreversible senescence)
clone    in Set_clones                  (dominant genetic mutation combination)
mat      in {0, 1, ..., max_mat}        (0 = stem-like/immature, max_mat = terminally mature)
```

Resident non-cancer tissue cells (normal organ cells, stromal fibroblasts, endothelial cells) inside both tumor boxes and healthy-margin boxes belong to a disjoint live state set `Set_healthy`:

```text
s = (dmg_DNA, dmg_phys, phase, lineage, mat)   in Set_healthy
```

where `lineage in Set_lineages` identifies the normal cell type. Resident healthy cells obey four biological rules:
1. No malignant mutation (`Prob1_i(mutation | s) = 0`) and no dedifferentiation (`mat -> mat - 1` has hazard `0`); daughter cells always keep the parent's `lineage`.
2. Strict contact inhibition so healthy cells stay mostly in `G0` quiescence under normal tissue packing.
3. Endogenous immune self-tolerance (`alpha_imm(lineage) = 0`), while allowing optional small CAR-T target expression (`alpha_CAR(lineage) >= 0`) to capture local on-target bystander harm.
4. Continuous immune pools (`Mac_i`, `E_iA`, `E_iX`, `E_CAR_iA`, `E_CAR_iX`) are governed by ODEs (Steps 11, 18, 19) and are EXCLUDED from `Set_healthy` so they are never double-counted or double-killed.

Define the combined live state space, death outcomes, single-cell space, daughter-tuple space, and full target space:

```text
Set_live   = Set_cancer U Set_healthy
Set_death  = { (death, mode) : mode in {apoptosis, necrosis, ablation_necrosis, rad_death, immune_lysis} }
Set_single = Set_live U Set_death
Set_tuple  = { (s_d1, s_d2) : s_d1 in Set_live, s_d2 in Set_live, valid under sparsity rules below }
Set_total  = Set_single U Set_tuple
```

Define the subset of senescent states (used for SASP secretions in Step 17):

```text
Set_sen = { s in Set_live : phase(s) = sen }
```

**Sparsity rules for `Set_tuple` (preventing state-space blow-up):**
When a parent cell in state `s = (dmg_DNA, dmg_phys, G2M, clone, mat)` divides into daughters `(s_d1, s_d2)`:
1. Both daughters reset to `phase = G1` (or `G0` under severe stress).
2. At most one single-step genetic mutational jump is allowed per division across the daughter pair (so daughter clones are restricted to `clone` or immediate 1-step mutant neighbors of `clone`).
3. Each daughter's maturity changes by at most `+1`, meaning `mat(s_d1)` and `mat(s_d2)` each belong to `{mat, min(mat + 1, max_mat)}`. (This captures symmetric self-renewal `(mat, mat)`, asymmetric division `(mat, mat + 1)`, and symmetric differentiation `(mat + 1, mat + 1)`.)

For convenience, total live cancer cells of a specific genetic clone in box `i` are:

```text
N_i,clone(t) = Sum over s in Set_cancer with clone(s) = clone of N_i,s(t)
N_cancer_i(t) = Sum over s in Set_cancer of N_i,s(t)
N_healthy_i(t) = Sum over s in Set_healthy of N_i,s(t)
N_tot_i(t) = N_cancer_i(t) + N_healthy_i(t)
```

**3. Intuition**

Replacing a single damage number and non-Markovian drug history with two small damage axes (`dmg_DNA`, `dmg_phys`, e.g., 0 to 3 each) keeps the model strictly Markovian under multi-drug therapy. A membrane-damaging drug raises `dmg_phys` (fast death or fast recovery), while a DNA-damaging drug or radiation raises `dmg_DNA` (slow repair, cycle arrest, senescence, or delayed death during division). Including cell-cycle `phase` and `mat` lets cycle-specific drugs target `S` or `G2M` while stem-like `mat = 0` and resting `G0` cells act as realistic drug-tolerant survivors. Restricting daughter tuples to single-step mutations stops the pair space from blowing up quadratically.

**4. Symbol list for Step 5**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `s, s_next` | Discrete cell state index (source `s in Set_live`, target `s_next in Set_total`) | discrete state |
| `dmg_DNA` | Discrete genomic / DNA damage level | `0, 1, ..., max_DNA` |
| `dmg_phys` | Discrete physical / membrane / organelle damage level | `0, 1, ..., max_phys` |
| `max_DNA`, `max_phys` | Maximum discrete levels of DNA and physical damage | small positive integers (e.g., 2 or 3) |
| `phase` | Discrete cell-cycle phase | `{G0, G1, S, G2M, sen}` |
| `clone` | Dominant cancer mutation combination label | element of `Set_clones` |
| `lineage` | Resident healthy tissue cell type label | element of `Set_lineages` |
| `mat` | Discrete cellular maturity level (0 = stem-like, `max_mat` = mature) | `0, 1, ..., max_mat` |
| `mode` | Death pathway label | `{apoptosis, necrosis, ablation_necrosis, rad_death, immune_lysis}` |
| `Set_cancer`, `Set_healthy` | Disjoint sets of live cancer states and live resident healthy states | finite sets |
| `Set_live`, `Set_sen` | All live integer states (`Set_cancer U Set_healthy`), and all senescent states | finite sets |
| `Set_death`, `Set_single` | Death outcome states `(death, mode)`, and `Set_live U Set_death` | finite sets |
| `Set_tuple`, `Set_total` | Valid daughter-cell pairs `(s_d1, s_d2)`, and `Set_single U Set_tuple` | finite sets |
| `N_i,clone(t)` | Total live cancer cells belonging to genetic clone `clone` in box `i` | integer >= 0 |

---

### Step 6: Cell Fate as a Three-Stage Markov Chain

**1. What this step does**

This step breaks every cell transition over one discrete time step `[t1, t2]` into three exact conditional stages using the probability chain rule, making transitions interpretable and keeping parameter tables manageable.

**2. The equations**

Instead of specifying one giant flat transition matrix `Trans_i(s, s_next)` directly, every live cell in state `s = (dmg_DNA, dmg_phys, phase, clone_or_lin, mat)` undergoes up to three conditional stages:

**Stage 1: Macro-event `e1`**

```text
e1 in {no_change, damage_change, cycle_change, mat_change, mutation, reproduce, death}
```

The biological rules for each macro-event are:
- `no_change`: Cell remains in exact state `s` (no state-changing event occurred over `[t1, t2]`).
- `damage_change`: Same `phase`, `clone`/`lineage`, and `mat`; under small `dt`, at most one damage axis changes by `+1` or `-1` (net damage or repair. If necessary, you can also do +2,+1,-1,-2 and so on. It all depends on parameter budgeting), so `(dmg_DNA_new, dmg_phys_new) != (dmg_DNA, dmg_phys)`.
- `cycle_change`: Same `(dmg_DNA, dmg_phys)`, `clone`/`lineage`, and `mat`; moves `phase` along allowed cycle transitions:
  - From `G0`: valid next phases are `{G1, sen}`.
  - From `G1`: valid next phases are `{G0, S, sen}`.
  - From `S`: valid next phases are `{G2M, sen}`.
  - From `G2M`: valid next phases are `{G1, sen}` (arrest/slippage without division, or senescence).
  - From `sen`: `cycle_change` is forbidden (irreversible senescence; hazard = `0`).
- `mat_change`: Same `(dmg_DNA, dmg_phys)`, `phase`, and `clone`/`lineage`; changes maturity by 1 step without division (`mat -> mat + 1` for normal maturation, or optional `mat -> mat - 1` for reversible cancer plasticity; `mat -> mat - 1` has hazard `0` for `Set_healthy`).
- `mutation`: Permanent genetic change (`clone -> clone_new != clone`, forbidden for `Set_healthy`), keeping `phase` and `mat` fixed while updating damage in Stage 3.
- `reproduce`: Parent cell is replaced by two daughter cells `(s_d1, s_d2) in Set_tuple`. Allowed ONLY from `phase = G2M` (hazard = `0` for `G0`, `G1`, `S`, `sen`, and `0` or strongly reduced at `mat = max_mat`).
- `death`: Cell leaves the live population via a specific death pathway `mode` (natural death, drug death, mitotic catastrophe, immune lysis, or slow senescent death). Dead cells are NOT simulated in future Markov steps.

**Stage 2: Conditional intermediate outcome `e2` given `(s, e1)`**
- If `e1 = no_change`: No draw needed (`s_next = s` with probability 1).
- If `e1 = damage_change`: Draw new damage pair `e2 = (dmg_DNA_new, dmg_phys_new) != (dmg_DNA, dmg_phys)` from valid 1-step neighbors. No Stage 3 needed.
- If `e1 = cycle_change`: Draw new phase `e2 = phase_new` from the valid branch set for `phase(s)` (including `sen`). No Stage 3 needed (damage stays unchanged).
- If `e1 = mat_change`: Draw `e2 = mat_new` in `{mat - 1, mat + 1}` (whichever are valid for state `s`). No Stage 3 needed (damage stays unchanged).
- If `e1 = death`: Draw death pathway `e2 = mode` in `{apoptosis, necrosis, immune_lysis}` (or other active biological death modes). No Stage 3 needed.
- If `e1 = mutation`: Draw new clone `e2 = clone_new != clone`. Proceeds to Stage 3.
- If `e1 = reproduce`: Draw daughter clone-maturity-phase pair `e2 = ((clone_d1, mat_d1, phase_d1), (clone_d2, mat_d2, phase_d2))` **jointly as a tuple** (because the two daughters are NOT independent). Proceeds to Stage 3.

**Stage 3: Damage state update (ONLY for `mutation` and `reproduce`)**
- If `e1 = mutation`: Draw new damage pair `(dmg_DNA_new, dmg_phys_new)` given `(s, mutation, clone_new)` and combine with `clone_new` to form `s_next`.
- If `e1 = reproduce`: Draw daughter damage pairs `((dmg_DNA_d1, dmg_phys_d1), (dmg_DNA_d2, dmg_phys_d2))` given `(s, reproduce, e2)` and combine with `e2` to form `s_next = (s_d1, s_d2)`.

**Exact Chain-Rule Composition:**

```text
Trans_i(s, s_next) =
  Prob1_i(no_change | s)                                                        if s_next = s
  Prob1_i(e1 | s) * Prob2_i(e2 | s, e1)                                         if e1 in {damage_change, cycle_change, mat_change, death}
  Prob1_i(e1 | s) * Prob2_i(e2 | s, e1) * Prob3_i(s_next | s, e1, e2)           if e1 in {mutation, reproduce}
```

Sum constraint for every live state `s in Set_live`:

```text
Sum over s_next in Set_total of Trans_i(s, s_next) = 1
```

**3. Intuition**

Splitting one big transition into three conditional stages is exact, not an approximation. It follows the standard probability rule `P(A and B and C) = P(A) * P(B | A) * P(C | A, B)`. Placing senescence (`sen`) as a branch inside `cycle_change` keeps the cell-cycle states cleanly unified. Keeping `cycle_change` and `mat_change` separate from damage updates prevents unnecessary parameter duplication, while drawing daughter traits jointly as a tuple preserves real biological correlations during cell division.

**4. Symbol list for Step 6**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `e1` | Stage 1 macro-event label | `{no_change, damage_change, cycle_change, mat_change, mutation, reproduce, death}` |
| `e2` | Stage 2 conditional outcome given `(s, e1)` | damage pair, phase, mat, mode, clone, or daughter tuple |
| `Trans_i(s, s_next)` | Full one-step transition probability from `s` to `s_next` in box `i` | `[0, 1]` |
| `Prob1_i(e1 \| s)` | Stage 1 probability of macro-event `e1` from state `s` in box `i` | `[0, 1]` |
| `Prob2_i(e2 \| (s, e1))` | Stage 2 probability of outcome `e2` given `(s, e1)` in box `i` | `[0, 1]` |
| `Prob3_i(s_next \| (s, e1, e2))` | Stage 3 probability of final state `s_next` given `(s, e1, e2)` in box `i` | `[0, 1]` |

---

### Step 7: Hazard Rates and Single-Step Transition Probabilities

**1. What this step does**

This step converts continuous local chemical concentrations (drugs, oxygen, nutrients, acid, lysis) into continuous-time hazard rates, and integrates them over `[t1, t2]` to produce exact, properly normalized Stage 1, Stage 2, and Stage 3 probabilities.

**2. The equations**

**a) Saturating Hill Response and Healthy-Baseline Centering**

For every modeled substance `q in Set_sub` inside grid box `i` at time `t`, define its dimensionless saturating Hill response:

```text
h_q(t, i) = ( C_q(t, i)^hill_q ) / ( C_q(t, i)^hill_q + EC50_q^hill_q )
```
To ensure baseline natural rates `haz0` represent a cell under normal healthy blood conditions with zero drugs:
- For dynamic substances (`q in Set_sub_dyn`): set `h_ref_q = 0`.
- For homeostatic and endogenous substances (q in Set_sub_homeo U Set_sub_endo): set `h_ref_q = ( C_homeo_q^hill_q ) / ( C_homeo_q^hill_q + EC50_q^hill_q )`
  
  *(Note: when C_homeo_q = 0, such as MMP and lysis, this gives h_ref_q = 0 automatically; when C_homeo_q > 0, such as O2, glucose, and acid, it gives the exact normal blood baseline.)*

Define the centered shift `dh_q(t, i)` (for multiplicative modulation) and the non-negative additive drive `h_add_q(t, i)` (0 at healthy drug-free baseline):

```text
dh_q(t, i) = h_q(t, i) - h_ref_q

h_add_q(t, i) = h_q(t, i)                          if q in Set_sub_dyn
h_add_q(t, i) = max( 0, h_ref_q - h_q(t, i) )      if q in Set_sub_homeo   (hypoxia / starvation deficit)
h_add_q(t, i) = max( 0, h_q(t, i) - h_ref_q )      if q in Set_sub_endo    (excess above baseline; equals h_q when C_homeo_q = 0)
```

*(Blanket Hill notation: Tissue- and immune-specific Hill responses used later -- h_Mac_q, h_u,q, h_E_q, h_CAR_q, h_mem_q -- follow this exact same Hill formula using that tissue or immune class's own EC50 and hill parameters.)*

**b) General Chemical Hazard Rate Formula (Multiplicative + Additive + 2-Way Interactions)**

For any Stage 1 state-changing event `e1 != no_change` from live state `s` in box `i`, the chemical-driven hazard rate is:

```text
haz1_chem_i(s, e1, t) =
    haz0(s, e1) * exp( Sum over q in Set_sub of [ Beta_mult(s, e1, q) * dh_q(t, i) ]
                       + Sum over q < r in Set_sub of [ Beta_int(s, e1, q, r) * dh_q(t, i) * dh_r(t, i) ] )
  + max(0, Sum over q in Set_sub of [ Add_haz(s, e1, q) * h_add_q(t, i) ]
           + Sum over q < r in Set_sub of [ Add_int(s, e1, q, r) * h_add_q(t, i) * h_add_r(t, i) ])
```

*(Sign note for Beta_int: Because dh_q < 0 for hypoxia/starvation deficits while dh_r > 0 for drugs, the product dh_q * dh_r is negative for a deficit-drug pair, so the sign of Beta_int must be interpreted accordingly. Alternatively, replace dh_q with -h_add_q inside deficit interaction terms.)*

*(Note: Higher-order 3-way or 4-way interactions follow the same pattern if needed; set interaction terms to `0` for non-interacting substances.)*

**c) Coupling Crowding (Step 12) and Immune Killing (Steps 18 and 19) into Effective Hazards**

Before computing Stage 1 probabilities, apply the local mechanical crowding factor `phi_crowd_i(s, t)` (Step 12) and immune-killing hazards `haz_death_Tcell_i(s, t)` and `haz_death_CAR_i(s, t)` (Steps 18 and 19):

```text
For e1 = reproduce (valid only when phase(s) = G2M):
  haz1_i(s, reproduce, t) = haz1_chem_i(s, reproduce, t) * phi_crowd_i(s, t)

For e1 = cycle_change (built from valid next-phase sub-hazards so crowding throttles G0 -> G1 and G1 -> S):
  For each valid phase_next from phase(s):
    haz_cyc_sub_i(s, phase_next, t) = rate2_chem_i(s, cycle_change, phase_next, t) * phi_crowd_i(s, t)
                                      if (phase(s) = G0 and phase_next = G1) or (phase(s) = G1 and phase_next = S)
    haz_cyc_sub_i(s, phase_next, t) = rate2_chem_i(s, cycle_change, phase_next, t)
                                      otherwise (e.g., G1 -> G0, G1 -> sen, S -> G2M, G2M -> G1)
  haz1_i(s, cycle_change, t) = Sum over valid phase_next of haz_cyc_sub_i(s, phase_next, t)

For e1 = death:
  haz1_i(s, death, t) = haz1_chem_i(s, death, t) + haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)

For e1 in {damage_change, mat_change, mutation}:
  haz1_i(s, e1, t) = haz1_chem_i(s, e1, t)
```

**d) Stage 1 Competing-Risks Survival Integral over `[t1, t2]`**

Assuming `dt = t2 - t1` is small enough that a cell makes at most one state-changing jump per step (single-jump approximation, `HazTot_i * dt << 1`):

```text
HazTot_i(s, t) = Sum over e1 in {damage_change, cycle_change, mat_change, mutation, reproduce, death} of haz1_i(s, e1, t)

Surv_i(s, t1, t) = exp( - Integral from u = t1 to t of HazTot_i(s, u) du )

Prob1_i(e1 | s)        = Integral from t = t1 to t2 of [ haz1_i(s, e1, t) * Surv_i(s, t1, t) ] dt
                         for each e1 != no_change

Prob1_i(no_change | s) = Surv_i(s, t1, t2)
```

Check: Because `d/dt Surv_i(s, t1, t) = -HazTot_i(s, t) * Surv_i(s, t1, t)`, summing all Stage 1 probabilities gives `(1 - Surv_i(s, t1, t2)) + Surv_i(s, t1, t2) = 1` identically.

**e) Stage 2 Decoupled Instantaneous Weights and Conditional Probabilities**

For any Stage 1 event `e1 != no_change`, let `Set_out2(s, e1)` be the set of valid Stage 2 outcomes `e2`. Define a decoupled positive rate `rate2_i(s, e1, e2, t)` using the same Hill-response formula (for `cycle_change`, set `rate2_i(s, cycle_change, phase_next, t) = haz_cyc_sub_i(s, phase_next, t)`). Normalize at time `t` to get instantaneous weights that sum to 1:

```text
weight2_i(e2 | s, e1, t) = rate2_i(s, e1, e2, t) / ( Sum over e2_prime in Set_out2(s, e1) of rate2_i(s, e1, e2_prime, t) )
```

Average `weight2_i` over the exact conditional time at which Stage 1 event `e1` happened inside `[t1, t2]`:

```text
Prob2_i(e2 | s, e1) =
    [ Integral from t = t1 to t2 of ( weight2_i(e2 | s, e1, t) * haz1_i(s, e1, t) * Surv_i(s, t1, t) ) dt ]
    / Prob1_i(e1 | s)
```

Special rule for e1 = death (coupling Stage 2 death modes to immune killing):

Let Set_out2_chem(s, death) = {apoptosis, necrosis} be the non-immune biological death modes, with chemical rates rate2_chem_i(s, death, mode, t) summing to R_chem_death(t).

Define normalized chemical mode weights:

```text
  w2_chem_i(mode | s, t) = rate2_chem_i(s, death, mode, t) / R_chem_death(t)   (0 if R_chem_death = 0)
```

Set the effective Stage 2 death-mode rates as:

```text
  rate2_i(s, death, mode, t)         = haz1_chem_i(s, death, t) * w2_chem_i(mode | s, t)   for mode in {apoptosis, necrosis}
  rate2_i(s, death, immune_lysis, t) = haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

*(Check: These rates sum identically to haz1_i(s, death, t). When no immune cells kill in box i, Prob2_i(immune_lysis | s, death) = 0 strictly.)*

Zero-probability guard (Steps 7e and 7f):
``Prob2_i(e2 | s, e1)`` is evaluated ONLY when ``Prob1_i(e1 | s) > 0``, and ``Prob3_i(s_next | s, e1, e2)`` is evaluated ONLY when ``Prob1_i(e1 | s) * Prob2_i(e2 | s, e1) > 0``. Whenever ``Prob1_i(e1 | s) = 0`` (e.g., reproduce outside G2M or mutation on Set_healthy), set ``Trans_i(s, s_next) = 0`` directly without dividing by zero.

**f) Stage 3 Decoupled Instantaneous Weights (Only for `mutation` and `reproduce`)**

For `e1 in {mutation, reproduce}` and chosen Stage 2 outcome `e2`, let `Set_out3(s, e1, e2)` be the set of valid final states `s_next`. Define a decoupled positive rate `rate3_i(s, e1, e2, s_next, t)` and normalize at time `t`:

```text
weight3_i(s_next | s, e1, e2, t) =
    rate3_i(s, e1, e2, s_next, t) / ( Sum over y in Set_out3(s, e1, e2) of rate3_i(s, e1, e2, y, t) )
```

Average `weight3_i` over the conditional event time of `(e1, e2)`:

```text
Prob3_i(s_next | s, e1, e2) =
    [ Integral from t = t1 to t2 of ( weight3_i(s_next | s, e1, e2, t) * weight2_i(e2 | s, e1, t) * haz1_i(s, e1, t) * Surv_i(s, t1, t) ) dt ]
    / ( Prob1_i(e1 | s) * Prob2_i(e2 | s, e1) )
```

**Exact Product Cancellation:** Multiplying Stage 1 * Stage 2 * Stage 3 cancels the denominators cleanly and recovers the exact continuous-time transition integral:

```text
Trans_i(s, s_next) = Integral from t = t1 to t2 of
                     [ haz1_i(s, e1, t) * weight2_i(e2 | s, e1, t) * weight3_i(s_next | s, e1, e2, t) * Surv_i(s, t1, t) ] dt
```

*(Note on why there is no "no_change" in Stage 2 or Stage 3: Stage 1 asks whether any alarm clock rings during `[t1, t2]`, leaving probability `Surv_i(s, t1, t2)` that none rings. Stages 2 and 3 condition on an event `e1` having already happened at time `t`, so the cell must pick one valid outcome and there is no second waiting-time clock. Because `weight2_i` and `weight3_i` sum to 1 at every `t`, `Prob2_i` and `Prob3_i` automatically sum to 1 with zero leftover mass.)*

**3. Intuition**

The hazard equation splits into two clear biological mechanisms. The multiplicative part (`haz0 * exp(...)`) speeds up or slows down natural processes (such as nutrients boosting division or drugs slowing DNA repair) while staying strictly positive. Here `exp(0) = 1` is neutral, so at healthy drug-free conditions the baseline rate `haz0` stays unchanged.

The additive part (`max(0, Sum Add_haz * h_add_q + Sum Add_int * h_add_q * h_add_r)`) adds new parallel pathways that never occur naturally (`haz0 = 0`, such as direct drug-induced membrane rupture). We do NOT wrap this additive part inside a bare `exp(...)`, because `exp(0) = 1` would inject a fake hazard of `1` even when no drug is present. Instead, `h_add_q` is already a saturating Hill curve from `0` to `1`, so `Add_haz * h_add_q` directly follows the standard pharmacology Emax law, where `Add_haz` is the maximum hazard rate of substance `q` at full saturation. In competing-risks math, independent parallel pathways simply add their hazard rates together.

For two drugs acting together, the pairwise term `Add_int * h_add_q * h_add_r` captures synergy (`> 0`) or antagonism (`< 0`), and `max(0, ...)` ensures strong antagonism never creates a negative hazard. This linear pairwise interaction is an empirical modeling choice (for example, one could instead write a smooth multiplicative interaction `Add_haz * h_add_q * exp(Sum G_int * h_add_r)`, which matches the same single-drug Emax law and agrees to first order for small interactions, differing only in how smoothly strong antagonism approaches zero). We use the `max(0, ...)` form here because it is symmetric across drug pairs, uses fewer parameters, and mirrors the pairwise structure of the multiplicative term.

Integrating hazards over `[t1, t2]` means fast drug spikes and wash-outs inside a time step are captured accurately instead of using a single frozen snapshot.

**4. Symbol list for Step 7**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `h_q(t, i)` | Saturating Hill response of substance `q` in box `i` at time `t` | `[0, 1]` |
| `EC50_q` | Half-maximal effective concentration of substance `q` | concentration > 0 |
| `hill_q` | Hill steepness exponent of substance `q` | > 0 |
| `h_ref_q` | Physiological baseline Hill response (`0` for dynamic and zero-baseline endogenous; physiological baseline for homeostatic and buffered endogenous like acid) | `[0, 1]` |
| `dh_q(t, i)` | Centered Hill shift `h_q(t, i) - h_ref_q` for multiplicative modulation | `[-1, 1]` |
| `h_add_q(t, i)` | Non-negative additive drive (0 at healthy drug-free baseline) | `[0, 1]` |
| `haz0(s, e1)` | Baseline natural hazard rate of event `e1` from state `s` under healthy conditions | `>= 0` (1 / time) |
| `Beta_mult(s, e1, q)` | Multiplicative sensitivity of `(s, e1)` to substance `q` | real number |
| `Beta_int(s, e1, q, r)` | 2-way multiplicative interaction (synergy > 0, antagonism < 0) between `q` and `r` | real number |
| `Add_haz(s, e1, q)` | Maximum direct additive hazard rate induced by substance `q` | `>= 0` (1 / time) |
| `Add_int(s, e1, q, r)` | 2-way additive interaction between `q` and `r` | real number |
| `haz1_chem_i(s, e1, t)` | Chemical-driven Stage 1 hazard rate before crowding/immune hooks | `>= 0` (1 / time) |
| `haz1_i(s, e1, t)` | Effective Stage 1 hazard rate including crowding and immune killing | `>= 0` (1 / time) |
| `haz_cyc_sub_i` | Sub-hazard for each valid next cell-cycle phase inside `cycle_change` | `>= 0` (1 / time) |
| `HazTot_i(s, t)` | Total exit hazard rate from state `s` in box `i` | `>= 0` (1 / time) |
| `Surv_i(s, t1, t)` | Survival probability that no Stage 1 event happens in `[t1, t]` | `(0, 1]` |
| `rate2_i`, `weight2_i` | Stage 2 decoupled positive rate and normalized instantaneous weight | `>= 0`, `[0, 1]` |
| `rate3_i`, `weight3_i` | Stage 3 decoupled positive rate and normalized instantaneous weight | `>= 0`, `[0, 1]` |

---

### Step 8: Fast Cell Counting with Multinomial Draws

**1. What this step does**

This step aggregates identical cells in each grid box into fast Multinomial probability draws instead of simulating individual cells one by one, and computes exact local births, deaths, inflows, outflows, mean, and variance.

**2. The equations**

Conditional on the state counts and substance trajectories at the start of `[t1, t2]`, transition probabilities `Trans_i(s, s_next)` are fixed for the step, and individual cells jump independently.

For each individual cell `c_idx = 1, ..., N_i,s(t1)` starting in live state `s`, its one-hot outcome indicator vector follows a 1-trial Multinomial distribution:

```text
Ind_i(s, c_idx) ~ Multinomial( 1, (Trans_i(s, y) : y in Set_total) )
```

Summing `Ind_i(s, c_idx)` over all `N_i,s(t1)` cells in state `s` collapses millions of cells into a single Multinomial draw per starting state `s`:

```text
Count_i(s, :) = Sum over c_idx = 1 to N_i,s(t1) of Ind_i(s, c_idx)
              ~ Multinomial( N_i,s(t1), (Trans_i(s, y) : y in Set_total) )
```

and the vectors `Count_i(s, :)` are mutually independent across different starting states `s in Set_live`.

Define the reward function `rew(s -> s_next, s_target)` as the number of live cells of state `s_target` produced when one cell makes the transition `s -> s_next`:

```text
rew(s -> s_next, s_target) =
  1   if s_next in Set_live and s_next = s_target
  2   if s_next = (s_d1, s_d2) in Set_tuple and s_d1 = s_target and s_d2 = s_target
  1   if s_next = (s_d1, s_d2) in Set_tuple and exactly one of s_d1, s_d2 equals s_target
  0   otherwise (including all death outcomes)
```

The new local integer count of live state `s_target` inside box `i` after Markov transitions (and before spatial migration in Step 12) is:

```text
N_i,s_target_local(t2) = Sum over s in Set_live of Sum over s_next in Set_total of
                         [ rew(s -> s_next, s_target) * Count_i(s, s_next) ]
```

**Exact Conditional Mean and Variance:**

Because `Count_i(s, :)` are independent across `s in Set_live`, the conditional expectation and conditional variance given the start-of-step state at `t1` are closed-form:

```text
E_s_target(s) = Sum over s_next in Set_total of [ rew(s -> s_next, s_target) * Trans_i(s, s_next) ]

E[ N_i,s_target_local(t2) | t1 ] = Sum over s in Set_live of [ N_i,s(t1) * E_s_target(s) ]

Var[ N_i,s_target_local(t2) | t1 ] =
    Sum over s in Set_live of
    [ N_i,s(t1) * ( Sum over s_next in Set_total of [ rew(s -> s_next, s_target)^2 * Trans_i(s, s_next) ] - E_s_target(s)^2 ) ]
```

We keep both the random stochastic draw `N_i,s_target_local(t2)` (essential when rare resistant clones have small counts like 1 to 10 cells) and the mean-field version `E[N_i,s_target_local(t2) | t1]` (useful for fast deterministic inference).

**Exact Birth, Death, Inflow, and Outflow Bookkeeping:**

When a parent cell divides, the parent is removed and two daughters are born. Separating true cell deaths by pathway `mode` from dividing parents gives exact accounting for downstream volume (Step 11) and immune priming (Step 18):

```text
TrueDeath_i,s(t2, mode) = Count_i(s, (death, mode))
DivParent_i,s(t2)       = Sum over y in Set_tuple of Count_i(s, y)

Birth_i,s(t2)     = Sum over s_src in Set_live of Sum over y in Set_tuple of [ rew(s_src -> y, s) * Count_i(s_src, y) ]
Death_out_i,s(t2) = ( Sum over mode of TrueDeath_i,s(t2, mode) ) + DivParent_i,s(t2)
In_i,s(t2)        = Sum over s_src in Set_live with s_src != s of Count_i(s_src, s)
Out_i,s(t2)       = Sum over s_dst in Set_live with s_dst != s of Count_i(s, s_dst)
```

These satisfy the exact local population balance identity:

```text
N_i,s_local(t2) = N_i,s(t1) + Birth_i,s(t2) - Death_out_i,s(t2) + In_i,s(t2) - Out_i,s(t2)
```

**3. Intuition**

Running a random number generator for every cell in a 10-billion-cell tumor is impossible. Grouping identical cells in a box into one Multinomial draw per state gives the EXACT same probability distribution in a tiny fraction of a second, whether a box has 5 cells or 5 million cells. Keeping `TrueDeath_i,s(t2, mode)` strictly separate from `DivParent_i,s(t2)` ensures that a dividing parent is never mistaken for a dead cell that creates necrotic debris or triggers immune alarms.

**4. Symbol list for Step 8**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `Ind_i(s, c_idx)` | One-hot transition indicator vector for cell `c_idx` starting in state `s` | vector of 0s and one 1 |
| `Count_i(s, s_next)` | Number of cells in box `i` transitioning from `s` to `s_next` in `[t1, t2]` | integer >= 0 |
| `rew(s -> s_next, s_target)` | Number of live cells of state `s_target` produced by `s -> s_next` | `{0, 1, 2}` |
| `N_i,s_local(t2)` | Count of state `s` in box `i` after local Markov step and before migration | integer >= 0 |
| `E_s_target(s)` | Expected number of `s_target` cells produced by one cell starting in `s` | `[0, 2]` |
| `TrueDeath_i,s(t2, mode)` | Count of state `s` cells that truly died via `mode` (excludes dividing parents) | integer >= 0 |
| `DivParent_i,s(t2)` | Count of state `s` parent cells that divided during `[t1, t2]` | integer >= 0 |
| `Birth_i,s(t2)` | Count of new state `s` daughter cells born inside tuples during `[t1, t2]` | integer >= 0 |
| `Death_out_i,s(t2)` | Count of state `s` cells lost to true death or replaced as dividing parents | integer >= 0 |
| `In_i,s(t2)` | Count of cells transitioning into state `s` from other live states (no birth) | integer >= 0 |
| `Out_i,s(t2)` | Count of state `s` cells transitioning out to other live states (no death/birth) | integer >= 0 |

**5. Tiny example**

Suppose box `i` starts with `N_i,s(t1) = 100` cells in a dividing `G2M` state `s`, with probabilities `Trans_i(s, s) = 0.50` (no change), `Trans_i(s, (s_G1, s_G1)) = 0.30` (normal division into two `G1` daughters), and `Trans_i(s, (death, apoptosis)) = 0.20`. Instead of 100 separate draws, we run one `Multinomial(100, (0.50, 0.30, 0.20))` draw, yielding for example `(52, 28, 20)`. Then `52` stay in `s`, `DivParent_i,s = 28`, `TrueDeath_i,s(apoptosis) = 20`, and `Birth_i,s_G1 = 2 * 28 = 56` new `G1` daughters enter state `s_G1`.

---

### Step 9: Drug and Substance Transport (PK)

**1. What this step does**

This step tracks how drugs, active metabolites, oxygen, nutrients, and tumor-made molecules move between the bloodstream, the rest of the body, and every 3D grid box over continuous time.

**2. The equations**

We divide the whole body and tumor grid into compartments:
- `c`: central compartment (blood plasma and highly perfused organs plus well-perfused tumor boxes).
- `c_non`: central compartment excluding the tumor.
- `p_body`: peripheral body tissues excluding the tumor (less perfused organs and tissues).
- `Set_Nc`: subset of active grid boxes that are well perfused (high blood flow).
- `Set_Np`: subset of active grid boxes that are poorly perfused (low blood flow).

Define the compartment sets:

```text
Set_Sc   = {c, c_non} U Set_Nc
Set_Sp   = {p_body} U Set_Np
Set_comp = {p_body, c, c_non} U Set_grid_active(t)
```

For any substance `q in Set_sub` and any compartment `comp in Set_comp`, amount `Amt_q(t, comp)`, concentration `C_q(t, comp)`, and apparent distribution volume `AV_q(comp)` are linked by:

```text
Amt_q(t, comp) = C_q(t, comp) * AV_q(comp)
C_q(t, comp)   = Amt_q(t, comp) / AV_q(comp)
```

**Geometry link and conservation constraints (between clinical scans):**

For each fixed grid box `i`, apparent volume scales with fixed box volume `V_geom_i`. We separate box-to-box shared-face diffusion (`k_diff_q(i, j)` for `j in Nbr_i(t)`, using harmonic mean diffusivity `D_eff_q_ij`) from direct capillary blood-to-box exchange (`k_vasc_q(i)`):

```text
AV_q(i)        = K_part_q(i) * V_geom_i
D_eff_q_ij     = ( 2 * D_eff_q_i * D_eff_q_j ) / ( D_eff_q_i + D_eff_q_j )
k_diff_q(i, j) = ( D_eff_q_ij * Area_ij / d_ij ) / AV_q(i)     for j in Nbr_i(t)
k_diff_q(i, j) = 0                                             if j is not in Nbr_i(t)

k_vasc_q(i)    = direct capillary blood-to-box exchange rate constant for substance q in box i
                 (1 / time, >= 0; high in well-perfused Set_Nc boxes, low or near 0 in poorly
                 perfused Set_Np boxes; intensive parameter, unchanged on split and averaged on merge)
```

*(Optional dynamic extension: if a substance distributes strictly inside changing fluid/cell spaces between scans, `AV_q(i, t) = VolFluid_i(t) + lam_cell_q * VolCell_i(t) + lam_ecm_q * VolECM_i(t)` may be used; whenever `AV_q(i, t)` changes, always hold `Amt_q(t, i)` fixed and recompute `C_q(t, i) = Amt_q(t, i) / AV_q(i, t)` so zero mass is created or lost.)*

Because `D_eff_q_ij = D_eff_q_ji` and `Area_ij = Area_ji`, diffusion equilibrium (**detailed balance**) holds identically across all neighbor pairs, even where a coarse box borders a finely split box (and similarly for direct blood exchange between `p_body` or box `i` and `c`):

```text
k_diff_q(i, j) * AV_q(i) = D_eff_q_ij * Area_ij / d_ij = k_diff_q(j, i) * AV_q(j)
```

For well-perfused boxes in `Set_Nc` (excluding any box temporarily inside an intratumoral injection set `Set_loc_q` from Step 10):

```text
C_q(t, i)  = C_q(t, c) = C_q(t, c_non)                          for all i in Set_Nc \ Set_loc_q
AV_q(c)    = AV_q(c_non) + Sum over i in Set_Nc \ Set_loc_q of AV_q(i)
Amt_q(t,c) = Amt_q(t, c_non) + Sum over i in Set_Nc \ Set_loc_q of Amt_q(t, i)
k_diff_q(comp1, comp2) = 0                                      if comp1, comp2 in Set_Sc \ Set_loc_q
```

**Optional convective solute transport (interstitial fluid drug drag):**

Using the conservative, non-negative directed fluid fluxes `Q_fl_i_to_j`, `Q_vasc_in_i`, `beta_fl_i * Q_vasc_out_i`, and `Q_lymph_eff_i` from Step 13 (held quasi-static over `[t, t + dt]`), define upwind neighbor convective flux and transvascular/lymphatic convective flux for any box `i`:

```text
Conv_nbr_q(t, i) = rf_q * Sum over j in Nbr_i(t) of [ Q_fl_j_to_i * C_q(t, j) - Q_fl_i_to_j * C_q(t, i) ]

Conv_vl_q(t, i)  = rf_vasc_q * ( Q_vasc_in_i * C_q_blood - beta_fl_i * Q_vasc_out_i * C_q(t, i) )
                 - rf_q * Q_lymph_eff_i * C_q(t, i)
```

where `C_q_blood = C_q(t, c)` for Categories 1 and 2, and `C_q_blood = C_homeo_q` for Category 3. Setting `rf_q = 0` and `rf_vasc_q = 0` disables convective drag for pure diffusion.

**Partition of substances into three transport categories:**

We split `Set_sub = Set_sub_dyn U Set_sub_homeo U Set_sub_endo`:

**Category 1: Dynamic substances (`q in Set_sub_dyn`)**
Includes chemotherapy drugs, active/toxic systemic metabolites, monoclonal antibodies (`anti_PD1`, `anti_CTLA4`, `toci`), cytokines (`IL2`), steroids (`dex`), and vaccine adjuvants (`adj`).

*(Note on bulky protein immunotherapies: Large monoclonal antibodies such as `anti_PD1`, `anti_CTLA4`, and `toci` (~150 kDa) naturally take lower effective tissue diffusivity `D_eff_q_i` and lower convective sieving factors `rf_vasc_q`, `rf_q` than small-molecule chemotherapy drugs, automatically capturing slower antibody penetration into high-pressure tumor cores.)*

The three mass-conserving ODEs for Category 1 substances are:

```text
1) Non-tumor peripheral body (a = p_body):
dAmt_q(t, p_body) / dt =
  - k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  - ( k_decay_q + k_bind_q(p_body) ) * Amt_q(t, p_body)

2) Any tumor or margin box running its own local ODE: a in (Set_Np U Set_loc_q)
   (Set R_q_inj(t, a) = 0 if a is not in Set_loc_q; for any neighbor j in Set_Nc \ Set_loc_q,
    substitute Amt_q(t, j) = C_q(t, c) * AV_q(j) and C_q(t, j) = C_q(t, c)):
dAmt_q(t, a) / dt =
    R_q_inj(t, a)
  + Sum over j in Nbr_a(t) of [ k_diff_q(j, a) * Amt_q(t, j) - k_diff_q(a, j) * Amt_q(t, a) ]
  - k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) )
  - ( k_decay_q + k_bind_q(a) ) * Amt_q(t, a)
  + Conv_nbr_q(t, a)
  + Conv_vl_q(t, a)

3) Central pool c (representing c_non U (Set_Nc \ Set_loc_q), including organ-dependent clearance
   k_elim_q(t) from Step 15, hepatic metabolite inflow MetabIn_q(t) from Step 17, and exact
   opposite capillary, face-diffusion, and convective return across Set_Np U Set_loc_q):
dAmt_q(t, c) / dt =
    R_q_sys(t)
  + MetabIn_q(t)
  - k_elim_q(t) * Amt_q(t, c)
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

*(Note on `k_bind_q(a)`: local cellular binding/consumption in poorly perfused boxes is updated once per discrete time step as a linear function of local cell counts plus a small tissue baseline intercept, and held quasi-static over `[t, t + dt]`. At high concentrations or for receptor-saturating antibodies (target-mediated drug disposition, TMDD), `-k_bind_q(a) * Amt_q(t, a)` is a low-concentration linear approximation of Michaelis-Menten uptake `-Vmax_bind_q(a) * C_q(t, a) / (Km_bind_q + C_q(t, a))`.)*

**Category 2: Homeostatic substances (`q in Set_sub_homeo`)**
Includes oxygen (`O2`), glucose, and baseline blood nutrients maintained at steady arterial levels by the lungs and liver. Do NOT solve a central ODE (otherwise peripheral consumption would artificially drain arterial oxygen). Clamp `Set_Sc`:

```text
C_q(t, comp)   = C_homeo_q                  for all comp in Set_Sc
Amt_q(t, comp) = C_homeo_q * AV_q(comp)     for all comp in Set_Sc
```

For poorly perfused boxes `a in Set_Np`, solve Equation (2) above with `R_q_inj(t, a) = 0`, `k_decay_q = 0`, and `C_q(t, c) = C_homeo_q` as the steady supply boundary.

**Category 3: Endogenous / tumor-produced substances (`q in Set_sub_endo`)**
Includes MMP enzymes (`MMP`), metabolic acid (`acid`), necrotic lysis/SASP signal (`lysis`), and locally activated short-lived prodrug metabolites (Step 17). Clamp systemic blood concentration to baseline `C_homeo_q` (`0` for `MMP` and `lysis`, `> 0` for buffered `acid`), and solve the local ODE across ALL active grid boxes `i in Set_grid_active(t)` (both `Set_Nc` and `Set_Np`):

```text
dAmt_q(t, i) / dt =
    Prod_q(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_homeo_q * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)
```

*(Quasi-static perfusion note: Between clinical MRI/CT scans, the classification `(Set_Nc, Set_Np)`, partition coefficients `K_part_q(i)`, capillary exchange rates `k_vasc_q(i)`, and diffusivities `D_eff_q_i` are held piecewise-constant and recalibrated when new imaging arrives.)*

**3. Intuition**

Splitting tumor boxes into well-perfused (`Set_Nc`) and poorly perfused (`Set_Np`) saves huge computation: boxes right next to working blood vessels immediately match blood drug levels, while diffusion-limited interior boxes evolve locally and form realistic drug and oxygen drop-offs. Splitting substances into three categories prevents two subtle physics bugs: clamping oxygen in blood stops the simulated patient from suffocating, and keeping tumor-secreted molecules in Category 3 stops local enzymes or acid at the tumor rim from being diluted away into the entire body's blood volume. Adding upwind fluid drag captures a key barrier in real solid tumors: high interior fluid pressure pushes bulky drugs like antibodies outward against diffusion.

**4. Symbol list for Step 9**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `c`, `c_non`, `p_body` | Central blood+well-perfused pool, non-tumor central pool, non-tumor peripheral body | compartment labels |
| `Set_Nc`, `Set_Np` | Well-perfused and poorly perfused active grid box sets | subsets of `Set_grid_active(t)` |
| `Set_Sc`, `Set_Sp`, `Set_comp` | Combined central set, peripheral set, and all PK compartments | finite sets |
| `Set_sub_dyn`, `Set_sub_homeo`, `Set_sub_endo` | Category 1 (dynamic), Category 2 (homeostatic), Category 3 (tumor-produced) substance sets | partition of `Set_sub` |
| `Amt_q(t, comp)` | Total amount (moles or mass) of substance `q` in compartment `comp` | `>= 0` |
| `C_q(t, comp)` | Concentration of substance `q` in compartment `comp` (`Amt_q / AV_q`) | `>= 0` |
| `AV_q(comp)` | Apparent volume of distribution of substance `q` in `comp` | volume `> 0` |
| `K_part_q(i)` | Tissue-to-plasma partition coefficient of substance `q` in box `i` | `> 0` |
| `D_eff_q_i`, `D_eff_q_ij` | Effective diffusivity of substance `q` in box `i`, and harmonic mean across face `(i, j)` | length^2 / time `> 0` |
| `Area_ij`, `d_ij` | Shared face area and center-to-center distance between neighbor boxes `i` and `j` | area `> 0`, length `> 0` |
| `k_diff_q(comp1, comp2)` | First-order shared-face diffusive transfer rate constant (and `p_body <-> c` rate) | `>= 0` (1 / time) |
| `k_vasc_q(i)` | Local capillary blood-to-box exchange rate constant of substance `q` in box `i` | `>= 0` (1 / time) |
| `k_elim_q(t)` | Time-dependent systemic elimination rate of dynamic substance `q` from `c` (Step 15) | `> 0` (1 / time) |
| `k_bind_q(comp)` | Local cellular binding/consumption rate constant of substance `q` | `>= 0` (1 / time) |
| `k_decay_q` | Natural chemical/enzymatic inactivation rate constant of substance `q` | `>= 0` (1 / time) |
| `C_homeo_q` | Clamped physiological blood concentration of Category 2 or Category 3 substance `q` | `>= 0` |
| `Prod_q(t, i)` | Local production/release rate of Category 3 substance `q` inside box `i` | `>= 0` (amount / time) |
| `R_q_sys(t)` | Systemic IV administration rate of substance `q` into blood `c` | `>= 0` (amount / time) |
| `rf_q`, `rf_vasc_q` | Interstitial tissue and transvascular convective sieving factors for substance `q` | `[0, 1]` |
| `Conv_nbr_q`, `Conv_vl_q` | Upwind neighbor and vascular/lymphatic convective solute fluxes into box `i` | amount / time |

---

### Step 10: Direct Intratumoral Injection

**1. What this step does**

This step models drugs, immunotherapies, or adjuvants injected directly into the tumor via a needle rather than through a vein, while keeping total injected mass strictly conserved.

**2. The equations**

Split the total administration rate of any Category 1 substance `q` into systemic IV delivery and local intratumoral injection across active boxes:

```text
R_q(t)       = R_q_sys(t) + Sum over i in Set_grid_active(t) of R_q_inj(t, i)
R_q_inj(t, i) = w_inj_q,i * R_q_loc(t)
```

where the depot spread weights satisfy `w_inj_q,i >= 0` and `Sum over i of w_inj_q,i = 1`. For an instantaneous bolus injection of `Dose_q` at time `t0`:

```text
Amt_q(t0+, i) = Amt_q(t0-, i) + w_inj_q,i * Dose_q
```

Define `Set_loc_q` as the set of **local-ODE grids** for substance `q`: every box in the injection depot and its surrounding affected neighbors while `|C_q(t, i) - C_q(t, c)| > tol_loc_q`. On `Set_loc_q`, the uniform-blood shortcut `C_q(t, i) = C_q(t, c)` is suspended even for boxes in `Set_Nc`. Each box `i in Set_loc_q` evolves by its own local ODE using the dynamic central concentration `C_q(t, c)`:

```text
dAmt_q(t, i) / dt =
    R_q_inj(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_q(t, c) * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)
```

For exact mass conservation:
1. Any box `i in (Set_loc_q intersect Set_Nc)` has its apparent volume `AV_q(i)` temporarily subtracted from `AV_q(c)` (and its amount from `Amt_q(t, c)`) upon entering `Set_loc_q`, and added back when `|C_q(t, i) - C_q(t, c)| <= tol_loc_q` and `i` leaves `Set_loc_q`.
2. The exact opposite blood-washout term `+ Sum over i in Set_loc_q of k_vasc_q(i) * (Amt_q(t, i) - C_q(t, c) * AV_q(i))` enters `dAmt_q(t, c) / dt` in Step 9.
3. Any physical liquid volume injected with the drug enters Step 13 as an external fluid inflow `Q_inj_i(t) = w_inj_q,i * R_vol_inj(t)`.

**3. Intuition**

If we injected drug into a well-perfused box (`Set_Nc`) without suspending the uniform-blood shortcut, the model would instantly dilute the needle dose across the whole body's bloodstream. Pulling the depot boxes temporarily into `Set_loc_q` lets a high local drug peak act on the tumor while slowly washing out into the blood, naturally capturing why local injection gives strong tumor kill with much lower systemic side effects (like autoimmune organ damage in Step 15).

**4. Symbol list for Step 10**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `R_q(t)`, `R_q_loc(t)` | Total administration rate and total local intratumoral injection rate of `q` | `>= 0` (amount / time) |
| `R_q_inj(t, i)` | Rate of substance `q` injected directly into box `i` | `>= 0` (amount / time) |
| `w_inj_q,i` | Spatial depot spread weight of injected substance `q` into box `i` | `[0, 1]`, sums to 1 |
| `Dose_q` | Total amount of substance `q` delivered in an instantaneous local bolus | `>= 0` |
| `Set_loc_q` | Active set of boxes running local ODEs for locally injected substance `q` | subset of `Set_grid_active(t)` |
| `tol_loc_q` | Concentration tolerance for a well-perfused box to exit `Set_loc_q` | `> 0` |
| `R_vol_inj(t)` | Total physical liquid volume injection rate of the needle depot | `>= 0` (volume / time) |

---

### Step 11: Tissue Volume Bookkeeping, Cell Swelling, and Debris Clearance

**1. What this step does**

This step computes the exact physical tissue volume inside each fixed grid box from five mutually exclusive components, models drug-driven cell swelling, tracks mitosis and death water shifts, evolves ECM via MMP enzymes, and tracks macrophage clearance of dead debris.

**2. The equations**

Total physical volume inside fixed box `i` is the sum of five mutually exclusive parts (nothing is counted twice):

```text
V_phys_i(t) = VolCell_i(t) + VolECM_i(t) + VolFluid_i(t) + VolDead_i(t) + VolOther_i(t)
```

**1) Cellular volume (`VolCell_i`) and dynamic swelling/shrinkage**

Includes all integer Markov cells (`Set_live`) PLUS the continuous immune ODE pools (macrophages `Mac_i`, endogenous T cells `E_iA, E_iX`, and CAR-T cells `E_CAR_iA, E_CAR_iX`):

```text
VolCell_i(t) = ( Sum over s in Set_live of [ N_i,s(t) * cellSize_i,s(t) ] )
             + Mac_i(t) * cellSize_Mac
             + ( E_iA(t) + E_iX(t) ) * cellSize_T
             + ( E_CAR_iA(t) + E_CAR_iX(t) ) * cellSize_CAR
```

Each integer cell state's individual volume `cellSize_i,s(t)` adjusts gradually toward a substance-dependent target volume:

```text
cellEffect_i,s(t)     = Sum over q in Set_sub of
                        [ beta_vol_s,q * ( C_q(t, i) / (K_vol_s,q + C_q(t, i)) - C_ref_q / (K_vol_s,q + C_ref_q) ) ]
targetCellSize_i,s(t) = baseCellSize_s * exp( cellEffect_i,s(t) )

cellSize_i,s_raw(t + dt) = cellSize_i,s(t)
                         + ( targetCellSize_i,s(t) - cellSize_i,s(t) ) * ( 1 - exp( -dt / tau_vol_s ) )
```

*(Note: `cellSize_i,s_raw(t + dt)` is checked against available free water in part 3 below before finalizing `cellSize_i,s(t + dt)`.)*

**2) Extracellular matrix (`VolECM_i`) and MMP degradation**

Dry ECM amount `ECMamt_i(t)` is synthesized by live cells (including stromal fibroblasts and cancer cells) and degraded by matrix-degrading enzymes (`q = MMP` in Category 3 PK, `C_homeo_MMP = 0`, decay `k_decay_MMP`):

```text
ECMsynth_i(t)  = Sum over s in Set_live of [ ecmProd_s * N_i,s(t) ]
Prod_MMP(t, i) = ( Sum over s in Set_live of [ p_mmp_s * N_i,s(t) ] ) + p_mmp_Mac * Mac_i(t)

h_MMP(t, i)    = ( C_MMP(t, i)^hill_MMP ) / ( EC50_MMP^hill_MMP + C_MMP(t, i)^hill_MMP )

ECMdegCoeff_i(t) = ( k_deg_0 + k_deg_max * h_MMP(t, i) )
                 * exp( Sum over q in Set_sub with q != MMP of [ beta_deg_q * dh_q(t, i) ] )
```

Holding `ECMsynth_i` and `ECMdegCoeff_i` quasi-static over `[t, t + dt]` yields an exact non-negative exponential update:

```text
If ECMdegCoeff_i(t) > 0:
  ECMamt_i(t + dt) = ECMamt_i(t) * exp( -ECMdegCoeff_i(t) * dt )
                   + ( ECMsynth_i(t) / ECMdegCoeff_i(t) ) * ( 1 - exp( -ECMdegCoeff_i(t) * dt ) )
Else:
  ECMamt_i(t + dt) = ECMamt_i(t) + ECMsynth_i(t) * dt

VolECM_i(t + dt) = ECMamt_i(t + dt) * ECMspecVol_i
```

*(Note: `ECMspecVol_i` is treated as piecewise-constant between clinical scans in this draft, and can later be made dynamic to capture changes in matrix hydration and composition.)*

**3) Interstitial fluid (`VolFluid_i`), mitosis water, and swelling lower-bound cap**

Free interstitial fluid excludes bound water inside `VolECM_i` and evolves as:

```text
VolFluid_i(t + dt) = VolFluid_i(t)
                   + ( netFluidEx_i(t) - cellWaterShift_i(t) - mitosisWaterRate_i(t) + deathWaterRate_i(t) ) * dt
```

Net new cellular volume created by division includes both integer Markov births (`Birth_i,s - DivParent_i,s`) and local continuous T-cell and CAR-T proliferation (`Prolif_T_i`, `Prolif_CAR_i` from Steps 18 and 19):

```text
dV_mitosis_raw_i       = ( Sum over s in Set_live of [ (Birth_i,s(t + dt) - DivParent_i,s(t + dt)) * cellSize_i,s(t) ] )
                       + ( Prolif_T_i(t) * cellSize_T + Prolif_CAR_i(t) * cellSize_CAR ) * dt
dV_mitosis_water_req_i = f_water_div * max(0, dV_mitosis_raw_i)
```

To guarantee `VolFluid_i(t + dt) >= VolFluid_min_i` strictly (never negative):

```text
dV_fluid_pre_i = max( 0, VolFluid_i(t) + ( netFluidEx_i(t) + deathWaterRate_i(t) ) * dt - VolFluid_min_i )

dV_mitosis_water_i    = min( dV_mitosis_water_req_i, dV_fluid_pre_i )
mitosisWaterRate_i(t) = dV_mitosis_water_i / dt

dV_avail_i     = dV_fluid_pre_i - dV_mitosis_water_i
dV_i,s_raw     = cellSize_i,s_raw(t + dt) - cellSize_i,s(t)
dV_swell_req_i = Sum over s in Set_live of [ N_i,s_local(t + dt) * dV_i,s_raw ]
```

If `dV_swell_req_i <= dV_avail_i`, set `cellSize_i,s(t + dt) = cellSize_i,s_raw(t + dt)` for all `s`. Otherwise, scale down ONLY the swelling states (`dV_i,s_raw > 0`):

```text
dV_pos_i      = Sum over s in Set_live with dV_i,s_raw > 0 of [ N_i,s_local(t + dt) * dV_i,s_raw ]
dV_neg_i      = Sum over s in Set_live with dV_i,s_raw < 0 of [ N_i,s_local(t + dt) * (-dV_i,s_raw) ]
alpha_swell_i = min( 1, ( dV_avail_i + dV_neg_i ) / dV_pos_i )

For s with dV_i,s_raw > 0:   cellSize_i,s(t + dt) = cellSize_i,s(t) + alpha_swell_i * dV_i,s_raw
For s with dV_i,s_raw <= 0:  cellSize_i,s(t + dt) = cellSize_i,s_raw(t + dt)
```

Then compute the capped water shift rate:

```text
cellWaterShift_i(t) = ( 1 / dt ) * Sum over s in Set_live of [ N_i,s_local(t + dt) * ( cellSize_i,s(t + dt) - cellSize_i,s(t) ) ]
```

**4) Dead cell debris (`VolDead_i`), water release on death, and macrophage clearance (`Mac_i`)**

When cells die via pathway `mode` (`TrueDeath_i,s`, strictly excluding dividing parents), fraction `gamma_debris(s, mode) in (0, 1]` remains as solid debris (roughly `0.45` to `0.70` for apoptosis, `0.25` to `0.40` for ruptured necrosis) and fraction `1 - gamma_debris(s, mode)` releases intracellular water into `VolFluid_i`:

```text
VolDead_inflow_i(t + dt) = Sum over s in Set_live, mode of
                           [ gamma_debris(s, mode) * TrueDeath_i,s(t + dt, mode) * cellSize_i,s(t) ]

deathWaterRate_i(t)      = ( 1 / dt ) * Sum over s in Set_live, mode of
                           [ ( 1 - gamma_debris(s, mode) ) * TrueDeath_i,s(t + dt, mode) * cellSize_i,s(t) ]
```

Check: `VolDead_inflow_i + deathWaterRate_i * dt = Sum over s, mode of TrueDeath_i,s * cellSize_i,s`, conserving total volume identically at the moment of death.

Define local debris volume fraction `phi_dead_i(t) = VolDead_i(t) / V_geom_i`. Continuous active macrophages `Mac_i(t)` (exempt from integer Markov transitions and Binomial migration) enter from blood scaled by bone-marrow output `W_marrow(t) / W_marrow0` (Step 15), increase recruitment in response to debris (and optionally `h_lysis`), and die via natural turnover plus chemotherapy toxicity (explicit 2-way synergy included; set `Add_Mac_int = 0` if not needed):

```text
d_Mac_chemo(C_vec_i(t)) = max( 0, Sum over q in Set_sub of [ Add_Mac_q * h_Mac_q(t, i) ]
                                  + Sum over q < r in Set_sub of [ Add_Mac_int_q,r * h_Mac_q(t, i) * h_Mac_r(t, i) ] )

dMac_i / dt = s_Mac_i * ( W_marrow(t) / W_marrow0 ) * V_geom_i
              * ( 1 + eta_Mac * ( phi_dead_i(t) / (phi_rec_Mac + phi_dead_i(t)) ) + eta_Mac_lys * h_lysis(t, i) )
            - ( d_Mac0 + d_Mac_chemo(C_vec_i(t)) ) * Mac_i(t)
```

Dead debris clears through passive autolysis (`k_auto_i`) plus saturable Michaelis-Menten macrophage phagocytosis (`k_phag_i`, parameterized with `phi_m50 * V_geom_i` so clearance stays invariant under octree splits and merges):

```text
k_phag_i(t)  = ( c_phag * Mac_i(t) ) / ( phi_m50 * V_geom_i + VolDead_i(t) )
k_clear_i(t) = k_auto_i + k_phag_i(t)

VolDead_i(t + dt) = VolDead_i(t) * exp( -k_clear_i(t) * dt ) + VolDead_inflow_i(t + dt)
```

**5) Other acellular space (`VolOther_i`)**

Tracks explicitly modeled non-cellular physical components not counted above (such as blood-vessel lumen volume or acellular deposits). Living endothelial cells belong in `VolCell_i`, never here. If none are modeled separately, set `VolOther_i(t) = 0`.

**3. Intuition**

A tumor does not change size only because cell numbers go up or down. Swelling cells, dense collagen buildup, immune cell flooding (pseudoprogression), and piled-up dead cores all change tumor volume on MRI. Tracking all five components strictly without overlap, drawing swelling and mitosis water from free fluid, and capping swelling so free water never turns negative keeps the tissue physics honest. Making macrophage phagocytosis saturable (`phi_m50`) captures a key real effect: after a massive chemo kill or ablation, macrophages get overwhelmed and dead debris piles up until more arrive or chemo stops suppressing them.

**4. Symbol list for Step 11**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `VolCell_i`, `VolECM_i`, `VolFluid_i`, `VolDead_i`, `VolOther_i` | Mutually exclusive physical volumes of live cells, hydrated ECM, free fluid, dead debris, and other acellular space in box `i` | volume `>= 0` |
| `cellSize_i,s(t)`, `baseCellSize_s` | Current average volume of state `s` in box `i`, and baseline reference volume | volume `> 0` |
| `cellSize_Mac`, `cellSize_T`, `cellSize_CAR` | Average individual cell volumes of macrophages, T cells, and CAR-T cells | volume `> 0` |
| `targetCellSize_i,s`, `cellEffect_i,s` | Drug/environment target volume and log-effect score for state `s` in box `i` | volume `> 0`, real |
| `beta_vol_s,q`, `K_vol_s,q`, `C_ref_q`, `tau_vol_s` | Swelling sensitivity, half-max concentration, reference concentration, and lag time constant | real, `> 0`, `>= 0`, `> 0` |
| `ECMamt_i`, `ECMspecVol_i` | Dry ECM amount in box `i`, and hydrated volume per unit dry ECM | mass `>= 0`, vol / mass |
| `ECMsynth_i`, `ecmProd_s`, `ECMdegCoeff_i` | ECM synthesis rate, per-cell ECM production, and effective degradation rate | mass / time, mass / (cell*time), 1 / time |
| `p_mmp_s`, `p_mmp_Mac`, `k_deg_0`, `k_deg_max`, `beta_deg_q` | MMP secretion rates, baseline/max ECM degradation rates, and modulator weights | `>= 0`, `>= 0`, real |
| `netFluidEx_i`, `cellWaterShift_i`, `mitosisWaterRate_i`, `deathWaterRate_i` | Interstitial fluid volume rates from exchange, swelling, division, and death | volume / time |
| `f_water_div`, `VolFluid_min_i`, `alpha_swell_i` | Water fraction of new divided cell volume, minimum fluid floor in box `i`, swelling cap factor | `(0, 1]`, `>= 0`, `[0, 1]` |
| `gamma_debris(s, mode)`, `VolDead_inflow_i` | Retained solid-debris volume fraction on death, and new debris volume added in step | `(0, 1]`, volume `>= 0` |
| `Mac_i(t)`, `phi_dead_i(t)` | Active macrophage count in box `i`, and dead debris volume fraction `VolDead_i / V_geom_i` | `>= 0`, `>= 0` |
| `s_Mac_i`, `eta_Mac`, `eta_Mac_lys`, `phi_rec_Mac`, `d_Mac0` | Macrophage influx per volume, debris/lysis recruitment boosts, half-max debris fraction, natural turnover | `>= 0`, `>= 0`, `>= 0`, `> 0`, `> 0` |
| `d_Mac_chemo`, `Add_Mac_q`, `Add_Mac_int_q,r`, `h_Mac_q` | Macrophage chemo death rate, single/2-way kill params, and macrophage Hill response | `>= 0`, `>= 0`, real, `[0, 1]` |
| `c_phag`, `phi_m50`, `k_auto_i`, `k_phag_i`, `k_clear_i` | Max volume cleared per macrophage, half-sat debris fraction, autolysis, phagocytic, and total clearance rates | vol / (cell*time), `> 0`, 1 / time |

---

### Step 12: Mechanical Crowding, Solid Pressure, and Cell Migration

**1. What this step does**

This step converts packed tissue volumes into mechanical contact inhibition (which slows cell-cycle entry and division), computes solid mechanical pressure, and moves integer live cells between neighbor boxes via active crawling and pressure pushing.

**2. The equations**

**a) Local solid packing fraction and mechanical contact inhibition**

All non-fluid components compete for physical space inside fixed box `i`:

```text
phi_solid_i(t) = ( VolCell_i(t) + VolECM_i(t) + VolDead_i(t) + VolOther_i(t) ) / V_geom_i
               = ( V_phys_i(t) - VolFluid_i(t) ) / V_geom_i
```

Let `phi_max_i <= 1 - VolFluid_min_i / V_geom_i` be the physical maximum solid packing fraction (typically `0.80` to `0.85`). The mechanical crowding factor for integer cell state `s` (and for local immune proliferation `phi_crowd_imm_i`) is:

```text
phi_crowd_i(s, t)  = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd(s) )
phi_crowd_imm_i(t) = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd_imm )
```

where `m_crowd(s) > 0` can differ between cancer states (higher `m_crowd`, looser crowding control) and resident healthy states `Set_healthy` (lower `m_crowd` or stricter `phi_max_healthy`, keeping normal tissue quiescent in `G0`). In Step 7, `phi_crowd_i(s, t)` multiplies `G0 -> G1`, `G1 -> S`, and `G2M -> reproduce` hazards.

**b) Solid mechanical pressure (`P_solid_i`)**

When solid packing rises above the stress-free threshold `phi_0` (`0 <= phi_0 < phi_max_i`), compressed cells and ECM generate solid pressure:

```text
P_solid_i(t) = K_solid * max( 0, phi_solid_i(t) - phi_0 )^gamma_p
```

*(Note: `VolECM_i` is treated as an anchored structural scaffold and `VolDead_i` as stationary debris; both raise `P_solid_i`, while pressure advection below pushes live cells.)*

**c) Stochastic inter-grid migration (active crawling + mechanical pushing)**

For each integer live cell state `s in Set_live` in box `i`, define the total out-migration rate to neighbor `j in Nbr_i(t)` as active crawling plus one-way Darcy solid-pressure pushing:

```text
r_mig_ij,s(t) = r_crawl_ij,s(t) + r_push_ij,s(t)

r_crawl_ij,s(t) = ( D_mot_s * Area_ij / ( V_geom_i * d_ij ) ) * Suit_ij,s(t)
Suit_ij,s(t)    = max( 0, 1 - ( phi_solid_j(t) / phi_max_j )^m_mig )
                * exp( -c_ecm_mig_s * phi_ecm_ij(t) )
                * exp( Sum over q in Set_sub of [ chi_mig_s,q * ( h_q(t, j) - h_q(t, i) ) ] )

r_push_ij,s(t)  = ( mu_adv_s * Area_ij / ( V_geom_i * d_ij ) ) * max( 0, P_solid_i(t) - P_solid_j(t) )
```

where `phi_ecm_ij(t) = 0.5 * ( VolECM_i(t) / V_geom_i + VolECM_j(t) / V_geom_j )`.

*(Optional ECM resistance on pushing: In dense fibrotic tumors where stiff collagen also resists bulk mechanical pushing, `mu_adv_s` inside `r_push_ij,s(t)` can be scaled by `exp( -c_ecm_adv * phi_ecm_ij(t) )`, where `c_ecm_adv >= 0` is the matrix pushing-resistance coefficient.)*

Using the same competing-risks survival integral over `[t, t + dt]` (with `R_mig_i,s(u) = Sum over j in Nbr_i(t) of r_mig_ij,s(u)`):

```text
tau_mig_i,s(t) = Integral from u = t to t + dt of R_mig_i,s(u) du
p_mig_i,s(t)   = 1 - exp( -tau_mig_i,s(t) )
p_mig_ij,s(t)  = [ Integral from u = t to t + dt of ( r_mig_ij,s(u) * exp( -Integral from v = t to u of R_mig_i,s(v) dv ) ) du ]
                 / p_mig_i,s(t)
```

Zero-rate guard: If tau_mig_i,s(t) = 0 (equivalently R_mig_i,s(t) = 0), set p_mig_i,s(t) = 0 and F_mig_out_i,s(t) = 0 directly without evaluating p_mig_ij,s(t).

Under the quasi-static simplification (holding `r_mig_ij,s(t)` constant over small `dt`), this simplifies directly to:

```text
p_mig_i,s(t)  = 1 - exp( -R_mig_i,s(t) * dt )
p_mig_ij,s(t) = r_mig_ij,s(t) / R_mig_i,s(t)
```

Draw total migrating cells out of box `i` and split them across neighbors:

```text
F_mig_out_i,s(t) ~ Binomial( N_i,s_local(t + dt), p_mig_i,s(t) )
( F_mig_i_to_j,s(t) : j in Nbr_i(t) ) ~ Multinomial( F_mig_out_i,s(t), ( p_mig_ij,s(t) : j in Nbr_i(t) ) )
```

Update cell counts and compute the exact **volume-conserving count-weighted cell size** so cells moving between boxes carry their physical volume with them:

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

Then set `cellSize_i,s(t + dt) <- cellSize_i,s_final(t + dt)` and recompute `VolCell_i(t + dt)` and `V_phys_i(t + dt)`.

*(Operator-splitting note: Running local Markov transitions before spatial migration assumes `dt` is small enough that a single cell rarely jumps state and crosses a grid face in the same step.)*

**3. Intuition**

Cells move for two different physical reasons. First, some clones actively crawl (`r_crawl`) toward nutrients or away from acid, slowed down by dense collagen fibers (`phi_ecm_ij`) unless MMP enzymes chew a path open. Second, even non-crawling cells get physically shoved outward (`r_push`) when dividing cells overstuff a box and raise solid pressure `P_solid_i`. Setting `phi_0` slightly below normal healthy tissue packing gives healthy tissue a small resting pressure, so when a tumor shrinks after chemo, healthy tissue naturally relaxes inward to fill the space.

**4. Symbol list for Step 12**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `phi_solid_i(t)` | Local solid volume fraction `(V_phys_i - VolFluid_i) / V_geom_i` | `>= 0` |
| `phi_max_i` | Maximum physical solid packing fraction in box `i` | `(0, 1]` |
| `phi_crowd_i(s, t)`, `phi_crowd_imm_i(t)` | Mechanical contact-inhibition crowding factors for state `s` and immune cells | `[0, 1]` |
| `m_crowd(s)`, `m_crowd_imm`, `m_mig` | Crowding steepness exponents for cell-cycle/reproduction, immune proliferation, and crawling | `> 0` |
| `P_solid_i(t)`, `K_solid`, `phi_0`, `gamma_p` | Local solid mechanical pressure, tissue stiffness, stress-free threshold, and pressure exponent | pressure `>= 0`, `> 0`, `[0, phi_max)`, `>= 1` |
| `D_mot_s`, `mu_adv_s` | Active crawling motility coefficient and pressure-pushing mobility of state `s` | length^2 / time, length^2 / (pressure*time) |
| `Suit_ij,s(t)`, `c_ecm_mig_s`, `chi_mig_s,q` | Neighbor crawling suitability, ECM hindrance factor, and chemotactic sensitivity to `q` | `>= 0`, `>= 0`, real |
| `phi_ecm_ij(t)` | Average ECM volume fraction across shared face `(i, j)` | `>= 0` |
| `r_mig_ij,s`, `r_crawl_ij,s`, `r_push_ij,s`, `R_mig_i,s` | Total, crawling, pushing, and summed out-migration rates from `i` to `j` | `>= 0` (1 / time) |
| `tau_mig_i,s`, `p_mig_i,s`, `p_mig_ij,s` | Integrated migration hazard, total exit probability, and neighbor choice probability | `>= 0`, `[0, 1]`, `[0, 1]` |
| `F_mig_out_i,s`, `F_mig_i_to_j,s` | Integer count of state `s` cells leaving box `i`, and moving from `i` to neighbor `j` | integer `>= 0` |
| `c_ecm_adv` | Physical ECM pushing-resistance coefficient scaling mu_adv_s | `>= 0` |

---

### Step 13: Interstitial Fluid Pressure, Fluid Exchange, and Flux Limiter

**1. What this step does**

This step computes interstitial fluid pressure from total box overfilling, calculates water flow across capillaries, lymphatics, and neighbor faces (Baxter-Jain transport), and applies a symmetric outflow limiter so free fluid never drops below its physical floor.

**2. The equations**

**a) Local interstitial fluid pressure (`P_fluid_i`)**

Fluid pressure responds to total physical volume mismatch relative to fixed box volume `V_geom_i`:

```text
P_fluid_i(t) = P_0 + K_fluid * ( ( V_phys_i(t) / V_geom_i ) - 1 )
```

**b) Raw physical fluid fluxes (Starling, Lymphatic, and Darcy laws)**

```text
Q_vasc_i(t)  = L_vasc_i * V_geom_i * ( P_cap_eff - P_fluid_i(t) )
Q_lymph_i(t) = L_lymph_i * V_geom_i * max( 0, P_fluid_i(t) - P_lymph )

kappa_fl_i(t)  = kappa_fl_0 * exp( -c_perm * phi_solid_i(t) )
kappa_fl_ij(t) = ( 2 * kappa_fl_i(t) * kappa_fl_j(t) ) / ( kappa_fl_i(t) + kappa_fl_j(t) )
```

Split raw fluxes into strictly non-negative inflow and outflow parts:

```text
Q_vasc_in_i  = max( 0,  Q_vasc_i(t) )
Q_vasc_out_i = max( 0, -Q_vasc_i(t) )
Q_raw_i_to_j = kappa_fl_ij(t) * ( Area_ij / d_ij ) * max( 0, P_fluid_i(t) - P_fluid_j(t) )   for j in Nbr_i(t)

Q_out_raw_i  = Q_vasc_out_i + Q_lymph_i(t) + Sum over j in Nbr_i(t) of Q_raw_i_to_j
```

**c) Conservative symmetric outflow flux limiter (`beta_fl_i`)**

Compute how much free water box `i` can safely drain above `VolFluid_min_i`:

```text
V_drain_max_i = max( 0, VolFluid_i(t) - VolFluid_min_i )

If Q_out_raw_i * dt > V_drain_max_i:
  beta_fl_i = V_drain_max_i / ( Q_out_raw_i * dt )
Else:
  beta_fl_i = 1
```

Scale all outgoing fluxes from box `i` by `beta_fl_i` BEFORE summing inflows into neighbors, and add any external intratumoral injection carrier fluid `Q_inj_i(t) >= 0` (from drug depots in Step 10 or CAR-T injections in Step 19):

```text
Q_fl_i_to_j   = beta_fl_i * Q_raw_i_to_j       (used as outflow for i AND exact inflow for j)
Q_vasc_eff_i  = Q_vasc_in_i - beta_fl_i * Q_vasc_out_i
Q_lymph_eff_i = beta_fl_i * Q_lymph_i(t)

netFluidEx_i(t) = Q_vasc_eff_i - Q_lymph_eff_i
                + Sum over j in Nbr_i(t) of ( Q_fl_j_to_i - Q_fl_i_to_j )
                + Q_inj_i(t)
```

**Stability note (octree CFL bound):** Both Darcy fluid flow and solid-pressure advection scale as `Area_ij / (V_geom_i * d_ij)`, which scales as `1 / d_ij^2`. Splitting a box 1-to-8 halves `d_ij` and increases explicit stiffness by 4x. Choose `dt` (or run fluid and advection on sub-steps `dt_sub = dt / n_sub`) satisfying the finest-box CFL bound:

```text
dt_sub << ( d_min^2 ) / max( K_fluid * kappa_fl_max, K_solid * mu_adv_max )
```

**3. Intuition**

Because tumors lack working lymphatic drains (`L_lymph_i` near 0 inside the core), fluid pressure `P_fluid_i` climbs close to capillary blood pressure `P_cap_eff`, driving water outward across the tumor rim and carrying drugs away (Step 9 convective drag). Scaling every outgoing flux by `beta_fl_i` BEFORE adding it to neighbors guarantees two things at once: no box can ever lose more water than it has above `VolFluid_min_i`, and every drop of water leaving box `i` arrives in box `j` with zero leak.

**4. Symbol list for Step 13**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `P_fluid_i(t)`, `P_0`, `K_fluid` | Local interstitial fluid pressure, baseline pressure, and bulk fluid stiffness | pressure, pressure, pressure `> 0` |
| `Q_vasc_i`, `L_vasc_i`, `P_cap_eff` | Raw vascular filtration rate, conductance per volume, and effective capillary pressure | vol / time, 1 / (pres*time), pressure |
| `Q_lymph_i`, `L_lymph_i`, `P_lymph` | Raw lymphatic drainage rate, conductance per volume, and valve pressure threshold | vol / time `>= 0`, 1 / (pres*time), pressure |
| `kappa_fl_i`, `kappa_fl_ij`, `kappa_fl_0`, `c_perm` | Local hydraulic permeability, harmonic face mean, base permeability, solid-packing sensitivity | len^2 / (pres*time), `> 0`, `>= 0` |
| `Q_vasc_in_i`, `Q_vasc_out_i`, `Q_raw_i_to_j`, `Q_out_raw_i` | Non-negative split raw inflows, outflows, directed Darcy flow, and total raw outflow | volume / time `>= 0` |
| `V_drain_max_i`, `beta_fl_i` | Max drainable fluid above floor, and symmetric outflow limiter factor | volume `>= 0`, `[0, 1]` |
| `Q_fl_i_to_j`, `Q_vasc_eff_i`, `Q_lymph_eff_i`, `Q_inj_i` | Limited directed Darcy flux, effective vascular/lymphatic fluxes, and external injection fluid rate | volume / time |
| `d_min`, `dt_sub`, `n_sub` | Smallest active box width, mechanical/fluid sub-step size, and number of sub-steps | length `> 0`, time `> 0`, integer `>= 1` |

---

### Step 14: Adaptive 3D Grid (Octree Split and Merge)

**1. What this step does**

This step dynamically refines spatial resolution (1-to-8 cube splitting) where tissue gradients are steep and coarsens uniform regions (8-to-1 cube merging) to save computation, while strictly conserving integer cell counts, continuous immune pools, tissue volumes, and drug mass.

**2. The equations**

**a) Scale-invariant composite grid dissimilarity (`Dissim_ij` and `Het_i`)**

For any pair of active neighbor boxes `i` and `j in Nbr_i(t)`, define three dimensionless distances in `[0, 1]`:

```text
1) Cell-state composition distance (Total Variation):
   Let p_i,s(t) = N_i,s(t) / N_tot_i(t).
   d_comp_ij(t) = 0.5 * Sum over s in Set_live of | p_i,s(t) - p_j,s(t) |    if N_tot_i > 0 and N_tot_j > 0
   d_comp_ij(t) = 0                                                           if N_tot_i = 0 and N_tot_j = 0
   d_comp_ij(t) = 1                                                           if exactly one of N_tot_i, N_tot_j is 0

2) Physical volume-fraction / packing distance:
   Let phi_cell_i = VolCell_i / V_geom_i, phi_ecm_i = VolECM_i / V_geom_i,
       phi_dead_i = VolDead_i / V_geom_i, phi_fluid_i = VolFluid_i / V_geom_i.
   d_dens_ij(t) = min( 1, 0.5 * ( |phi_cell_i - phi_cell_j| + |phi_ecm_i - phi_ecm_j|
                                  + |phi_dead_i - phi_dead_j| + |phi_fluid_i - phi_fluid_j| ) )

3) Microenvironment / substance distance (via normalized Hill responses):
   d_conc_ij(t) = max over q in Set_sub of [ omega_ref_q * | h_q(t, i) - h_q(t, j) | ]
```

Combine them with non-negative weights summing to 1 (`w_comp + w_dens + w_conc = 1`):

```text
Dissim_ij(t) = w_comp * d_comp_ij(t) + w_dens * d_dens_ij(t) + w_conc * d_conc_ij(t)
Het_i(t)     = max over j in Nbr_i(t) of Dissim_ij(t)
```

**b) 1-to-8 Octree Splitting with slope-limited gradient reconstruction**

Box `i` splits into 8 equal fixed sub-boxes `m = 1, 2, ..., 8` (`V_geom_m = V_geom_i / 8`, centers `x_box_m`) at the end of a step if `V_geom_i > V_min_box` AND any of the following holds:
- `Het_i(t) > Het_split` (steep clone, packing, or substance front), OR
- Box `i` is a coarse healthy-margin box that cancer cells just entered, OR
- Box `i` lies inside an active intratumoral drug depot (`Set_loc_q`) or receives direct CAR-T injection (`R_CAR_inj(t, i) > 0`).
*(Optional 2:1 balance rule: also split any neighbor `j` that would become more than 1 refinement level coarser than child `m`.)*

For any non-negative density or concentration field `u` defined at box centers:
1. Estimate spatial gradient `grad_u_i = (gx, gy, gz)` from face neighbors `j in Nbr_i(t)` via central differences or weighted least squares of `u_j - u_i = dot(grad_u_i, x_box_j - x_box_i)`.
2. Let `u_min = min(u_i, min over j in Nbr_i of u_j)` and `u_max = max(u_i, max over j in Nbr_i of u_j)`.
3. Pick the largest slope limiter `psi_lim_i in [0, 1]` such that all 8 child values satisfy:

```text
u_m = u_i + psi_lim_i * dot( grad_u_i, x_box_m - x_box_i )     (m = 1..8)
max( u_floor, u_min ) <= u_m <= u_max
```

(`u_floor = 0` for cells, ECM, dead debris, and concentrations; `u_floor = VolFluid_min_i / V_geom_i` for interstitial fluid fraction). Because `Sum over m=1..8 of (x_box_m - x_box_i) = 0`, the exact conservation weights sum identically to 1:

```text
If u_i > 0:  w_split_m(u) = u_m / ( 8 * u_i )
If u_i = 0:  w_split_m(u) = 1 / 8
```

Conservative transfer from parent `i` to children `m = 1..8`:

```text
Geometry & Intensive Parameters:
  Split any active intratumoral injection depot weights proportionally across children:
  w_inj_q,m = w_inj_q,i / 8   and   w_CAR_m = w_CAR_i / 8
  (unless the needle track is confined to specific sub-boxes, while keeping Sum_m w_inj_q,m = w_inj_q,i and Sum_m w_CAR_m = w_CAR_i).

  V_geom_m = V_geom_i / 8,   VolFluid_min_m = VolFluid_min_i / 8,   AV_q(m) = AV_q(i) / 8
  Inherit Set_Nc / Set_Np, Set_loc_q membership, K_part_q, k_vasc_q, D_eff_q, L_vasc, L_lymph, s_Mac,
  k_auto, kappa_fl_0, phi_max, k_inf, k_eff, k_inf_CAR, k_eff_CAR.

Integer Cell Counts (exact integer conservation):
  For each s in Set_live with N_i,s > 0:
    ( N_1,s, N_2,s, ..., N_8,s ) ~ Multinomial( N_i,s, ( w_split_1(N_s/V_geom), ..., w_split_8(N_s/V_geom) ) )
    cellSize_m,s = cellSize_i,s

  Lagged True Death Counts (for next step's Prod_lysis and Ag_tot):
  For each s in Set_live and mode with TrueDeath_i,s(t, mode) > 0:
    ( TrueDeath_1,s(t, mode), ..., TrueDeath_8,s(t, mode) ) ~
        Multinomial( TrueDeath_i,s(t, mode), ( w_split_1(TrueDeath/V_geom), ..., w_split_8(TrueDeath/V_geom) ) )

Continuous Immune Pools & Tissue Volumes (exact conservation):
  Mac_m      = w_split_m(Mac / V_geom)      * Mac_i
  E_mA       = w_split_m(E_A / V_geom)      * E_iA          (same for E_mX, E_CAR_mA, E_CAR_mX)
  ECMamt_m   = w_split_m(ECMamt / V_geom)   * ECMamt_i      (inherit ECMspecVol_m = ECMspecVol_i)
  VolFluid_m = w_split_m(VolFluid / V_geom) * VolFluid_i
  VolDead_m  = w_split_m(VolDead / V_geom)  * VolDead_i
  VolOther_m = w_split_m(VolOther / V_geom) * VolOther_i
  Recompute VolCell_m, VolECM_m, V_phys_m.

PK Substance Amounts (exact mass conservation):
  If i in (Set_Nc \ Set_loc_q) and q in (Set_sub_dyn U Set_sub_homeo):
    C_q(t, m)   = C_q(t, c)
    Amt_q(t, m) = C_q(t, c) * AV_q(m)
  Else:
    Reconstruct C_q_m via slope-limited gradient on C_q, and set:
    Amt_q(t, m) = C_q_m * AV_q(m)
    (Under optional dynamic AV_q(m), normalize Amt_q(t, m) = Amt_q(t, i) * [C_q_m * AV_q(m)] / Sum_m'[C_q_m' * AV_q(m')].)
```

Mark parent `i` inactive, activate children `m = 1..8`, and update neighbor lists `Nbr`, `Area`, `d`, `k_diff_q`, `k_bind_q`, and `Prod_q`.

**c) 8-to-1 Octree Merging (coarsening)**

Merging runs AFTER splitting on any complete 8-sibling group `m = 1..8` sharing one parent box `P` if ALL of these hold:
1. All 8 siblings are active leaf boxes and `V_geom_P = Sum_{m=1..8} V_geom_m <= V_max_box`.
2. All 8 siblings share the exact same perfusion class (all in `Set_Nc`, OR all in `Set_Np`).
3. For every locally injected substance `q`, all 8 siblings share the exact same `Set_loc_q` status (all in `Set_loc_q`, OR none in `Set_loc_q`).
4. Every adjacent sibling pair `(m, m')` satisfies `Dissim_mm'(t) < Dissim_merge`, where `Dissim_merge < Het_split` (hysteresis prevents rapid split-merge oscillation).
5. Merging preserves 2:1 neighbor balance (if enabled).

Conservative transfer from siblings `m = 1..8` to parent `P`:

```text
Geometry & Intensive Parameters:
  Sum any active intratumoral injection depot weights across the 8 siblings:
  w_inj_q,P = Sum_{m=1..8} w_inj_q,m   and   w_CAR_P = Sum_{m=1..8} w_CAR_m.

  Omega_P = Union_{m=1..8} Omega_m,   V_geom_P = Sum_{m=1..8} V_geom_m,   VolFluid_min_P = Sum_{m=1..8} VolFluid_min_m
  Inherit common Set_Nc/Set_Np and Set_loc_q status; average intensive parameters across the 8 equal siblings.

Integer Cells & Volume-Conserving Cell Sizes:
  N_P,s(t) = Sum_{m=1..8} N_m,s(t)
  If N_P,s(t) > 0:  cellSize_P,s(t) = [ Sum_{m=1..8} ( N_m,s(t) * cellSize_m,s(t) ) ] / N_P,s(t)
  If N_P,s(t) = 0:  cellSize_P,s(t) = ( 1 / 8 ) * Sum_{m=1..8} cellSize_m,s(t)
  Lagged True Death Counts:
    TrueDeath_P,s(t, mode) = Sum_{m=1..8} TrueDeath_m,s(t, mode)

Continuous Immune Pools & Tissue Volumes:
  Mac_P      = Sum_{m=1..8} Mac_m          (same sum for E_PA, E_PX, E_CAR_PA, E_CAR_PX)
  ECMamt_P   = Sum_{m=1..8} ECMamt_m,      VolECM_P = Sum_{m=1..8} VolECM_m
  If ECMamt_P > 0:  ECMspecVol_P = VolECM_P / ECMamt_P
  Else:             ECMspecVol_P = ( 1 / 8 ) * Sum_{m=1..8} ECMspecVol_m
  VolFluid_P = Sum_{m=1..8} VolFluid_m,    VolDead_P = Sum_{m=1..8} VolDead_m,   VolOther_P = Sum_{m=1..8} VolOther_m
  V_phys_P   = VolCell_P + VolECM_P + VolFluid_P + VolDead_P + VolOther_P

PK Apparent Volumes & Mass-Conserving Concentrations:
  AV_q(P)    = Sum_{m=1..8} AV_q(m)        (effective K_part_q(P) = AV_q(P) / V_geom_P)
  Amt_q(t,P) = Sum_{m=1..8} Amt_q(t, m)
  C_q(t, P)  = Amt_q(t, P) / AV_q(P) = [ Sum_{m=1..8} ( C_q(t, m) * AV_q(m) ) ] / [ Sum_{m=1..8} AV_q(m) ]
```

Mark siblings `m = 1..8` inactive, activate `P`, and update neighbor lists and rates.

**3. Intuition**

An entire 3D human tumor plus healthy margin has huge boring regions (like uniform healthy tissue far from the rim) next to sharp battlefronts (like the invading tumor rim or a drug-penetration cliff). Splitting 1 cube into 8 puts fine detail strictly where gradients are steep, while keeping boring zones coarse. Reconstructing child weights from neighbor slopes avoids boxy stair-stepping, Multinomial splitting keeps cell counts exact integers, and merging only when `Dissim_merge < Het_split` prevents a box from splitting and immediately merging back on the next step.

**4. Symbol list for Step 14**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `d_comp_ij`, `d_dens_ij`, `d_conc_ij` | Composition, volume-fraction, and Hill-concentration dissimilarities between neighbors `i, j` | `[0, 1]` |
| `Dissim_ij(t)`, `Het_i(t)` | Weighted pairwise dissimilarity and local maximum heterogeneity score of box `i` | `[0, 1]` |
| `w_comp`, `w_dens`, `w_conc`, `omega_ref_q` | Dissimilarity component weights (sum to 1) and per-substance refinement weights | `[0, 1]` |
| `V_min_box`, `V_max_box` | Minimum allowed split box volume and maximum allowed merged box volume | volume `> 0` |
| `Het_split`, `Dissim_merge` | Split trigger threshold and merge hysteresis threshold (`Dissim_merge < Het_split`) | `(0, 1)` |
| `grad_u_i`, `psi_lim_i`, `u_floor`, `w_split_m(u)` | Estimated gradient, slope limiter, physical floor, and conservative child weights (`m = 1..8`) | vector, `[0, 1]`, `>= 0`, `[0, 1]` |
| `P`, `m` | Merged parent box index and child sub-box index (`m = 1..8`) | grid indices |


---

### Step 15: Systemic Organ Toxicity and Clearance Feedback

**1. What this step does**

This step tracks drug and immunotherapy harm to healthy body organs across two categories (fast-renewing tissues and slow/non-dividing organs), and feeds liver and kidney injury back into systemic drug clearance.

**2. The equations**

**a) Fast-renewing healthy tissues: Generalized Friberg stem-cell transit model**

For each fast-renewing healthy tissue or blood lineage `u in {neutrophils, platelets, RBCs, lymphocytes, GI_mucosa, oral_mucosa}`, we track proliferating stem cells `Stem_u(t)`, `m_tr_u` maturation stages `Tr_u,1(t), ..., Tr_u,m_tr_u(t)`, and mature functional cells `W_u(t)`:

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
```

*(Note: Set the 2-way synergy coefficients `Emax_in_int_u,q,r` and `Emax_kl_int_u,q,r` to `0` if drug interactions are not needed for tissue `u`. Set `E_crs_u = 0` for non-marrow tissues like gut mucosa, and positive for bone-marrow lineages to capture CAR-T CRS hematotoxicity.)*

Exact healthy steady state before treatment (`W_u = W_u0`, `E_inhib_u = E_kill_u = 0`):

```text
Stem_u0 = Tr_u,1_0 = ... = Tr_u,m_tr_u_0 = ( k_circ_u / k_tr_u ) * W_u0
```

Mean transit lag through the maturation pipeline is `MTT_u = (m_tr_u + 1) / k_tr_u`. Setting `u = neutrophils`, `m_tr_u = 3`, `k_tr_u = k_circ_u`, and `E_kill_u = 0` recovers the classic 5-compartment Friberg (2002) model.

Safety constraint for schedule optimization, and marrow-health ratio fed into Steps 11 and 18 (`W_marrow` denotes `W_lymphocytes` or `W_neutrophils`):

```text
W_u(t) >= W_u_crit     for all t in [0, T] and all modeled u
```

**b) Slow or non-dividing organs: Cumulative / reversible organ damage (`Dmg_org`)**

For each slow-dividing or non-dividing healthy organ `org in {heart, kidney, liver, nerves, lung, gut, neuro}` (where `neuro` tracks central nervous system toxicity / ICANS), let `C_q(t, comp_org)` be the driving compartment concentration (`comp_org = c` for heart/liver/kidney/lung/neuro, or `p_body` for slow peripheral nerves). Organ damage `Dmg_org(t) >= 0` (scaled so `0` is healthy and `Dmg_org_max = 1` is clinically unacceptable injury) evolves as:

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
```

*(Note: Set `kap_org_int_q,r = 0` if two-drug organ toxicity synergy is not needed. Set `k_rep_org = 0` for purely irreversible cumulative injury like lifetime anthracycline heart toxicity. Set `c_car_bbb_org = 0` for non-CNS organs. For linear low-concentration cumulative AUC injury, `h_org_q(t)` may be replaced by `C_q(t, comp_org)`.)*

Safety constraint for schedule optimization:

```text
Dmg_org(t) <= Dmg_org_max     for all t in [0, T] and all modeled organs org
```

**c) Organ-to-PK clearance feedback**

Liver and kidney damage directly slow down central elimination `k_elim_q(t)` of Category 1 dynamic drugs and active metabolites in Step 9 (evaluated quasi-statically at the start of `[t, t + dt]`):

```text
k_elim_q(t) = max( k_elim_q_min,
                   k_elim_q0 * ( 1 - psi_liver_q * (Dmg_liver(t) / Dmg_liver_max)
                                   - psi_kidney_q * (Dmg_kidney(t) / Dmg_kidney_max) ) )
```

with `psi_liver_q >= 0`, `psi_kidney_q >= 0`, and `psi_liver_q + psi_kidney_q <= 1`. For large protein immunotherapies cleared by cellular catabolism (`anti_PD1`, `anti_CTLA4`, `toci`), set `psi_liver_q = psi_kidney_q = 0`.

**3. Intuition**

Local healthy cells inside the tumor are rarely the real reason doctors stop chemotherapy. The real dose limits are body-wide organ toxicities: bone marrow collapse (white blood cells hitting bottom 1 to 2 weeks after a dose), autoimmune organ inflammation (`irAE`) from checkpoint inhibitors, on-target off-tumor CAR-T attack on organs that weakly express the target marker, CRS brain stress (`ICANS`), and liver or kidney injury. Feeding `Dmg_liver` and `Dmg_kidney` back into `k_elim_q(t)` captures a dangerous real-world spiral: overdosing injures clearance organs, which slows drug removal, which makes blood drug levels stay higher for longer and causes even more injury.

**4. Symbol list for Step 15**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `u`, `comp_u` | Fast-renewing tissue index and driving PK compartment (`c` or `p_body`) | tissue label, compartment |
| `Stem_u(t)`, `Tr_u,idx(t)`, `W_u(t)` | Proliferating stem cells, transit stage `idx` (`1..m_tr_u`), and mature functional cells | concentration or count `>= 0` |
| `W_u0`, `W_u_crit`, `W_marrow(t)`, `W_marrow0` | Baseline healthy level, critical safety floor, and bone-marrow proxy count/baseline | `> 0` |
| `k_tr_u`, `k_circ_u`, `gamma_u`, `eps_u`, `m_tr_u` | Transit rate, mature clearance rate, rebound exponent, zero-floor, number of transit stages | `> 0`, `> 0`, `> 0`, `> 0`, integer `>= 1` |
| `E_inhib_u`, `E_kill_u`, `E_crs_u` | Stem-cell division inhibition, direct cytotoxic kill rate, and CRS marrow suppression weight | `[0, 1]`, `>= 0` (1/time), `[0, 1]` |
| `Emax_in_u,q`, `Emax_in_int_u,q,r`, `Emax_kl_u,q`, `Emax_kl_int_u,q,r`, `h_u,q` | Single-drug and 2-way synergy toxicity coefficients and tissue-specific Hill response | `[0, 1]` or `>= 0`, real, `[0, 1]` |
| `org`, `comp_org`, `Dmg_org(t)`, `Dmg_org_max` | Slow organ index, driving compartment, current damage index, and clinical ceiling | organ label, `>= 0`, `> 0` |
| `h_org_q`, `EC50_org_q`, `hill_org_q` | Organ-specific Hill response, half-max injury concentration, and Hill exponent | `[0, 1]`, `> 0`, `> 0` |
| `kap_org_q`, `kap_org_int_q,r`, `k_rep_org` | Single-drug and 2-way organ injury rates, and natural organ repair rate | `>= 0`, real, `>= 0` (1/time) |
| `kap_irAE_org`, `c_ctla_org`, `c_pd1_org`, `c_dual_org`, `eta_dex_irAE` | Autoimmune irAE injury rate, single/dual ICI weights, and steroid suppression | `>= 0`, `>= 0`, `[0, 1]` |
| `kap_off_org`, `alpha_CAR_org`, `K_off_org` | CAR-T off-tumor injury rate, healthy organ CAR-target expression, half-max CAR-T pool | `>= 0`, `[0, 1]`, `> 0` |
| `kap_crs_org`, `c_car_bbb_org`, `K_bbb_org` | CRS organ injury rate, CAR-T blood-brain barrier amplification factor, half-max CAR-T pool | `>= 0`, `>= 0`, `> 0` |
| `k_elim_q0`, `k_elim_q_min`, `psi_liver_q`, `psi_kidney_q` | Healthy central clearance, positive clearance floor, hepatic and renal clearance fractions | `> 0`, `> 0`, `[0, 1]` |

---

### Step 16: Cytokine Release Syndrome (CRS) and Rescue Drugs

**1. What this step does**

This step models the systemic inflammatory cytokine storm (CRS) triggered by CAR-T engagement and macrophage amplification (or high-dose IL-2), along with corticosteroid and tocilizumab rescue drugs.

**2. The equations**

**a) Global CAR-T target engagement and macrophage amplification signal**

Using local active CAR-T cells `E_CAR_iA(t)`, CAR-target tumor burden `N_CAR_pos_i(t)` (Step 19), and active macrophages `Mac_i(t)` (Step 11), define the octree-invariant global engagement signal:

```text
Eng_CAR_tot(t) = Sum over i in Set_grid_active(t) of
                 [ E_CAR_iA(t) * ( N_CAR_pos_i(t) / (K_eng * V_geom_i + N_CAR_pos_i(t)) )
                   * ( 1 + b_mac_crs * ( Mac_i(t) / (K_mac_crs * V_geom_i + Mac_i(t)) ) ) ]
```

**b) Systemic CRS cytokine ODE (`C_CRS`)**

Lumped systemic inflammatory cytokine concentration `C_CRS(t, c)` (representing IL-6 / IFN-gamma storm activity) evolves in blood `c` as:

```text
dC_CRS(t, c) / dt = ( 1 - eta_dex_crs * h_dex(t, c) )
                  * ( sigma_CRS * Eng_CAR_tot(t)
                      + sigma_CRS_off * E_CAR_c(t) * ( Sum over org of alpha_CAR_org )
                      + sigma_CRS_IL2 * h_IL2(t, c) * E_c(t) )
                  - k_clear_CRS * C_CRS(t, c)
```

**c) Tocilizumab rescue blockade and safety constraint**

Tocilizumab (`q = toci` in Category 1 PK) blocks IL-6 receptors on host tissues without stopping CAR-T cells from killing tumor cells. Effective tissue-damaging CRS level and its Hill signal (used in Step 15a and 15b) are:

```text
C_CRS_eff(t, c) = C_CRS(t, c) * ( 1 - eta_toci * h_toci(t, c) )
h_CRS_eff(t)    = ( C_CRS_eff(t, c)^hill_crs ) / ( EC50_crs^hill_crs + C_CRS_eff(t, c)^hill_crs )
```

Optimization safety constraint:

```text
C_CRS_eff(t, c) <= C_CRS_max     for all t in [0, T]
```

**3. Intuition**

When many CAR-T cells bind tumor targets at once, they activate nearby macrophages (`Mac_i`), which flood the bloodstream with inflammatory cytokines. Multiplying `K_eng` and `K_mac_crs` by `V_geom_i` keeps this signal completely unchanged if grid boxes split or merge. Steroids (`dex`) turn down cytokine production directly (at the cost of also slowing down T cells and CAR-T cells in Steps 18 and 19), while tocilizumab (`toci`) shields host organs from the storm without weakening tumor kill.

**4. Symbol list for Step 16**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `Eng_CAR_tot(t)` | Global macrophage-amplified CAR-T target engagement signal | `>= 0` (cells) |
| `K_eng`, `K_mac_crs`, `b_mac_crs` | Half-max target density, half-max macrophage density, and macrophage IL-6 amplification factor | cells/vol `> 0`, cells/vol `> 0`, `>= 0` |
| `C_CRS(t, c)`, `C_CRS_eff(t, c)`, `C_CRS_max` | Raw blood CRS cytokine level, tocilizumab-blocked effective CRS level, and safety cap | concentration `>= 0`, `> 0` |
| `h_CRS_eff(t)`, `EC50_crs`, `hill_crs` | Effective CRS Hill severity signal, half-max CRS concentration, and Hill exponent | `[0, 1]`, `> 0`, `> 0` |
| `sigma_CRS`, `sigma_CRS_off`, `sigma_CRS_IL2` | CRS cytokine release rates from tumor engagement, off-tumor CAR-T, and high-dose IL-2 | conc / (cell*time) `>= 0` |
| `k_clear_CRS`, `eta_dex_crs`, `eta_toci` | Blood CRS cytokine clearance rate, steroid suppression, and tocilizumab blockade efficiency | `> 0` (1/time), `[0, 1]`, `[0, 1]` |

---

### Step 17: Active Drug Metabolites and Cellular Byproducts

**1. What this step does**

This step couples active or toxic drug metabolites to parent drug conversion, and defines two lumped endogenous cellular byproduct fields (metabolic acid and necrotic lysis/SASP) inside the Category 3 PK transport layer. Chemically inactive waste is ignored because elimination rates already account for it.

**2. The equations**

**a) Active and toxic drug metabolites**

*Case 1: Systemic (liver/central) parent-to-metabolite cascade (Category 1)*

For any active or toxic systemic metabolite `q in Set_sub_dyn` (such as SN-38 from irinotecan, or cardiotoxic doxorubicinol), its metabolic production source term entering `dAmt_q(t, c) / dt` in Step 9 is:

```text
MetabIn_q(t) = Sum over r in Set_sub_dyn of [ frac_met(r -> q) * k_elim_r(t) * Amt_r(t, c) ]
```

with conservation constraint `Sum over q of frac_met(r -> q) <= 1` (assuming molar units; in mass units multiply by molecular weight ratio `MW_q / MW_r`). For protein immunotherapies (which break down into ordinary amino acids), set `frac_met(r -> q) = 0`. *(At very high doses where liver enzymes saturate, linear conversion may be replaced by a saturable Michaelis-Menten rate. In addition, if a parent drug splits heavily between liver metabolism and kidney excretion, `k_elim_r(t)` can be split into `k_elim_liver_r(t) + k_elim_kidney_r(t) + k_elim_other_r` so liver injury `Dmg_liver(t)` specifically scales hepatic metabolite creation.)*

*Case 2: Local tumor-activated prodrugs (Category 3)*

For prodrugs activated locally inside tumor tissue (such as hypoxia-activated prodrugs), track short-lived active metabolite `q in Set_sub_endo` (`C_homeo_q = 0`) with local production rate in box `i`:

```text
Prod_q(t, i) = Sum over r in Set_sub_dyn of [ frac_loc(r -> q, h_O2(t, i)) * k_act_r(i) * Amt_r(t, i) ]
```

where `k_act_r(i) <= k_bind_r(i)` is the local activation rate constant and `frac_loc(r -> q, h_O2)` is in `[0, 1]` (for a hypoxia-activated prodrug, `frac_loc = frac_max(r -> q) * (1 - h_O2(t, i))`). *(If a locally activated metabolite survives long enough in blood to cause systemic toxicity, track it in Category 1 with washout return into `c`, matching Step 10.)*

**b) Metabolic acidosis field (`q = acid`, Category 3)**

Tracked across all active boxes via Step 9's Category 3 ODE with buffered blood baseline `C_homeo_acid > 0`, `k_decay_acid = 0`, and `k_bind_acid(i) = 0`. Local production increases under hypoxia (Pasteur effect) on top of aerobic glycolysis (Warburg effect):

```text
Prod_acid(t, i) = Sum over s in Set_live of
                  [ p_acid_s * ( 1 + g_hyp_acid_s * ( 1 - h_O2(t, i) ) ) * N_i,s(t) ]
```

Its Hill signal `h_acid(t, i)` feeds into ECM degradation (`beta_deg_acid`, Step 11), PD hazards (Step 7, including normal-cell harm and weak-base drug neutralization via 2-way interactions), and T-cell / CAR-T exhaustion (Steps 18 and 19).

**c) Necrotic lysis and senescence SASP field (`q = lysis`, Category 3)**

Tracked across all active boxes via Step 9's Category 3 ODE with `C_homeo_lysis = 0` and natural breakdown `k_decay_lysis > 0`. Using true death counts from the most recently completed Markov step `[t - dt, t]` (avoiding circularity) plus continuous SASP secretion from senescent cells `Set_sen`:

```text
Prod_lysis(t, i) = ( 1 / dt ) * Sum over s in Set_live, mode of
                     [ sigma_lysis(mode) * TrueDeath_i,s(t, mode) * cellSize_i,s(t) ]
                 + Sum over s in Set_sen of [ sigma_sasp_s * N_i,s(t) ]
```

where `sigma_lysis(necrosis) >> sigma_lysis(apoptosis)` because necrotic cells burst open while apoptotic cells stay neatly packaged. Its Hill signal `h_lysis(t, i)` feeds into PD bystander toxicity and SASP effects (Step 7), macrophage recruitment (Step 11), and T-cell / CAR-T infiltration and chemotaxis (Steps 18 and 19).

**3. Intuition**

Modeling hundreds of individual chemical byproducts separately would make the model impossible to fit. Lumping cellular secretions into just two functional Category 3 fields (`acid` and `lysis`) captures the big biological effects cleanly: hypoxic cores turn acidic (suppressing T cells and chewing ECM) and dying necrotic cells spill alarms and toxins (causing bystander harm and pulling immune cells in). Because both fields reuse the Category 3 PK transport ODE, they automatically inherit diffusion, blood buffering, fluid drag, and exact octree split/merge conservation.

**4. Symbol list for Step 17**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `MetabIn_q(t)` | Systemic metabolic production rate of active/toxic metabolite `q` in blood `c` | `>= 0` (amount / time) |
| `frac_met(r -> q)` | Fraction of eliminated parent drug `r` converted into metabolite `q` | `[0, 1]`, sum over `q` `<= 1` |
| `frac_loc(r -> q, h_O2)`, `k_act_r(i)` | Local prodrug conversion fraction (function of oxygen) and local activation rate constant | `[0, 1]`, `>= 0` (1 / time) |
| `p_acid_s`, `g_hyp_acid_s` | Baseline aerobic acid secretion rate per cell `s`, and hypoxic glycolysis boost factor | amount / (cell*time) `>= 0`, `>= 0` |
| `sigma_lysis(mode)` | Lysis/DAMP signal release intensity per unit lysed cell volume for death pathway `mode` | amount / volume `>= 0` |
| `sigma_sasp_s` | Continuous SASP signal secretion rate per senescent cell `s in Set_sen` | amount / (cell*time) `>= 0` |

---

### Step 18: Endogenous Adaptive Immune System (T Cells)

**1. What this step does**

This step models the patient's natural adaptive T-cell response across two scales: systemic priming and expansion in blood/lymph nodes, and local active versus exhausted T-cell pools inside each 3D box that kill matching tumor clones.

**2. The equations**

All adaptive T-cell pools are continuous ODE variables EXEMPT from integer Markov transitions (no double-counting or double-killing), while contributing physically to `VolCell_i(t)` in Step 11.

**a) Global antigen presentation (`Ag_tot`) and systemic T-cell pool (`E_c`)**

Using true cancer cell deaths from the most recently completed Markov step `[t - dt, t]`:

```text
Ag_tot(t) = Ag_vac_sys(t)
          + ( 1 / dt ) * Sum over i in Set_grid_active(t) of
            [ ( 1 + b_apc * ( Mac_i(t) / (K_apc * V_geom_i + Mac_i(t)) ) + b_adj * h_adj(t, i) )
              * Sum over s in Set_cancer, mode of ( alpha_imm(clone(s)) * w_imm(mode) * TrueDeath_i,s(t, mode) ) ]
```

Define the shared systemic lymphocyte carrying-capacity factor `f_niche(t)` (shared with circulating CAR-T cells from Step 19), the immunotherapy-modulated priming rate `rho_prime_eff(t)`, and chemo-induced T-cell lymphodepletion `d_E_chemo` (with explicit 2-way synergy; set `Add_E_int = 0` if not needed):

```text
L_total_c(t) = E_c(t) + E_CAR_c(t) + E_CAR_mem(t)
f_niche(t)   = max( 0, 1 - L_total_c(t) / L_niche_max )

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

*(Large-reservoir simplification: if tumor T-cell uptake is tiny compared to the whole-body lymphoid pool, the `- Sum Influx_T_i + Sum Efflux_T_i` terms may be dropped from `dE_c / dt`.)*

**b) Local voxel active (`E_iA`) and exhausted (`E_iX`) T cells**

Blood-to-tissue entry, exit, local checkpoint exhaustion, reinvigoration, and IL-2-driven proliferation in fixed box `i`:

```text
Influx_T_i(t) = k_inf_i * V_geom_i * exp( -c_ecm_T * phi_ecm_i(t) ) * ( 1 + eta_T * h_lysis(t, i) ) * E_c(t)
Efflux_T_i(t) = k_eff_i * E_iA(t)

phi_evade_i(t) = [ Sum over clone in Set_clones of ( p_evade(clone) * N_i,clone(t) ) ]
                 / ( N_cancer_i(t) + eps_T * V_geom_i )

mu_exh_i(t) = ( mu_exh_0 + mu_tumor_exh * phi_evade_i(t)
                * ( 1 - eta_PD1 * h_PD1(t, i) ) * ( 1 - eta_CTLA4_loc * h_CTLA4(t, i) ) )
            * ( 1 + c_hyp_exh * ( 1 - h_O2(t, i) ) + c_acid_exh * h_add_acid(t, i) )

mu_rec_i(t) = mu_rec_0 * ( 1 + g_rec_PD1 * h_PD1(t, i) + g_rec_IL2 * h_IL2(t, i) )

Prolif_T_i(t) = rho_T_loc * h_IL2(t, i) * phi_crowd_imm_i(t) * ( 1 - eta_dex_T * h_dex(t, i) ) * E_iA(t)
```

Optional conservative neighbor-to-neighbor T-cell migration and chemotaxis (`T_nbr_flux_iA`, `T_nbr_flux_iX`; set `D_T = D_TX = 0` if blood infiltration dominates):

```text
J_TA_i_to_j(t) = D_T * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) )
               * exp( chi_T * ( h_lysis(t, j) - h_lysis(t, i) ) ) * ( E_iA(t) / V_geom_i )

J_TX_i_to_j(t) = D_TX * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) ) * ( E_iX(t) / V_geom_i )

T_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_TA_j_to_i(t) - J_TA_i_to_j(t) )
T_nbr_flux_iX(t) = Sum over j in Nbr_i(t) of ( J_TX_j_to_i(t) - J_TX_i_to_j(t) )
```

Local T-cell ODEs:

```text
dE_iA / dt = Influx_T_i(t) - Efflux_T_i(t) + Prolif_T_i(t)
           - mu_exh_i(t) * E_iA(t) + mu_rec_i(t) * E_iX(t)
           - ( d_E_loc0 + d_E_chemo(C_vec_i(t)) ) * E_iA(t)
           + T_nbr_flux_iA(t)

dE_iX / dt = mu_exh_i(t) * E_iA(t) - mu_rec_i(t) * E_iX(t)
           - ( d_EX_loc0 + d_E_chemo(C_vec_i(t)) ) * E_iX(t)
           + T_nbr_flux_iX(t)
```

**c) Ratio-dependent T-cell killing hazard (plugs into Step 7)**

For any live cancer state `s in Set_cancer` belonging to `clone(s)` in box `i` (and `0` for resident healthy states `s in Set_healthy` since `alpha_imm = 0`):

```text
r_imm_i(t) = E_iA(t) / ( N_cancer_i(t) + eps_T * V_geom_i )
h_imm(t, i) = ( r_imm_i(t)^p_imm ) / ( r_imm_i(t)^p_imm + r50_imm^p_imm )

haz_death_Tcell_i(s, t) = A_imm * alpha_imm(clone(s))
                        * ( 1 - b_evade * p_evade(clone(s)) * ( 1 - eta_PD1 * h_PD1(t, i) ) )
                        * h_imm(t, i)
```

**3. Intuition**

The adaptive immune system works like a feedback loop. When immunogenic tumor cells die (especially via necrosis, ablation, or radiation), macrophages present their antigens and expand the systemic hunter pool `E_c`. Those T cells try to enter tumor boxes, get slowed by thick collagen (`c_ecm_T`), get pulled in by lysis alarms (`eta_T`), and get worn down by tumor checkpoints, low oxygen, and acid (`mu_exh_i`). Checkpoint inhibitors (`anti_PD1`, `anti_CTLA4`) remove those brakes. Meanwhile, cancer clones that mutate toward lower `alpha_imm` or higher `p_evade` survive better, producing natural immune escape (immunoediting).

**4. Symbol list for Step 18**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `E_c(t)`, `E_c0` | Systemic tumor-reactive T-cell pool in blood/lymphoid space, and healthy baseline | cells `>= 0`, `> 0` |
| `E_iA(t)`, `E_iX(t)` | Local active and exhausted endogenous T-cell counts in box `i` | cells `>= 0` |
| `Ag_tot(t)`, `Ag_vac_sys(t)` | Global antigen presentation rate and external systemic cancer vaccine priming signal | antigen-cells / time `>= 0` |
| `alpha_imm(clone)`, `w_imm(mode)` | Clone immune visibility (antigenicity) and death-pathway immunogenicity weight | `>= 0` (`0` for `Set_healthy`), `>= 0` |
| `b_apc`, `K_apc`, `b_adj` | Macrophage antigen-presentation boost, half-max macrophage density, adjuvant boost | `>= 0`, cells/vol `> 0`, `>= 0` |
| `L_total_c(t)`, `L_niche_max`, `f_niche(t)` | Total circulating T+CAR-T pool, shared lymphoid capacity, and homeostatic niche factor | cells `>= 0`, `> 0`, `[0, 1]` |
| `s_E`, `rho_prime_0`, `rho_prime_eff`, `K_ag` | Baseline T-cell influx, base/effective priming rate, half-max antigen rate | cells/time, 1/time, antigen-cells/time |
| `g_CTLA4`, `g_IL2_c`, `eta_dex_T` | Systemic anti-CTLA-4 and IL-2 priming boosts, and steroid proliferation suppression | `>= 0`, `>= 0`, `[0, 1]` |
| `d_E0`, `d_E_loc0`, `d_EX_loc0`, `d_E_chemo` | Central, local active, local exhausted natural death rates, and chemo lymphodepletion rate | `> 0` (1/time), `>= 0` (1/time) |
| `Add_E_q`, `Add_E_int_q,r`, `h_E_q` | Single-drug and 2-way T-cell lymphodepletion kill params and T-cell Hill response | `>= 0`, real, `[0, 1]` |
| `Influx_T_i`, `Efflux_T_i`, `k_inf_i`, `k_eff_i`, `c_ecm_T`, `eta_T` | Blood-to-box T-cell entry/exit fluxes, rate constants, ECM barrier, lysis recruitment boost | cells/time, 1/(time*vol), 1/time, `>= 0`, `>= 0` |
| `p_evade(clone)`, `phi_evade_i`, `eps_T`, `b_evade` | Clone checkpoint evasion, weighted local evasion, density floor, killing-shield strength | `[0, 1]`, `[0, 1]`, cells/vol `> 0`, `[0, 1]` |
| `mu_exh_0`, `mu_tumor_exh`, `mu_exh_i`, `c_hyp_exh`, `c_acid_exh` | Base, tumor-driven, and total exhaustion rates, plus hypoxia and acid exhaustion multipliers | 1/time `>= 0`, `>= 0` |
| `eta_PD1`, `eta_CTLA4_loc`, `mu_rec_0`, `mu_rec_i`, `g_rec_PD1`, `g_rec_IL2` | Local checkpoint blockade efficiencies, base/effective recovery rates, PD-1/IL-2 recovery boosts | `[0, 1]`, 1/time `>= 0`, `>= 0` |
| `rho_T_loc`, `Prolif_T_i`, `D_T`, `D_TX`, `chi_T`, `J_TA_i_to_j`, `J_TX_i_to_j`, `T_nbr_flux_iA`, `T_nbr_flux_iX` | Local IL-2 T-cell proliferation rate/flux, tissue diffusivities, chemotaxis, face fluxes | 1/time, cells/time, len^2/time, `>= 0`, cells/time |
| `r_imm_i`, `r50_imm`, `p_imm`, `h_imm`, `A_imm`, `haz_death_Tcell_i` | Effector-to-target ratio, half-max ratio, Hill exponent, Hill kill signal, max kill rate, death hazard | `>= 0`, `> 0`, `> 0`, `[0, 1]`, 1/time `>= 0` |

---

### Step 19: Engineered CAR-T Cells

**1. What this step does**

This step models engineered living CAR-T cell therapy delivered via IV infusion or direct intratumoral injection, capturing homeostatic expansion after lymphodepletion, central memory persistence, physical solid-tumor entry barriers, local antigen-driven expansion, exhaustion, antigen escape, and epitope spreading.

**2. The equations**

**a) Clonal target antigen expression and split delivery**

Each clone `clone` (and optionally resident healthy lineage `lineage` for local on-target bystander toxicity) carries CAR target expression `alpha_CAR(clone) in [0, 1]` (for dual-target tandem CAR-T: `alpha_CAR = 1 - (1 - alpha_CAR1) * (1 - alpha_CAR2)`). Clones mutating to `alpha_CAR = 0` escape CAR-T attack.

Local and global CAR-target cancer burden:

```text
N_CAR_pos_i(t) = Sum over s in Set_cancer of [ alpha_CAR(clone(s)) * N_i,s(t) ]
Ag_CAR_tot(t)  = Sum over i in Set_grid_active(t) of N_CAR_pos_i(t)
```

Split total CAR-T delivery rate `R_CAR(t)` into IV infusion and direct intratumoral injection (with depot weights `w_CAR_i >= 0`, `Sum over i of w_CAR_i = 1`):

```text
R_CAR(t)       = R_CAR_sys(t) + Sum over i in Set_grid_active(t) of R_CAR_inj(t, i)
R_CAR_inj(t,i) = w_CAR_i * R_CAR_loc(t)
```

For instantaneous boluses at `t0`: `E_CAR_c(t0+) = E_CAR_c(t0-) + Dose_CAR_sys` (IV) or `E_CAR_iA(t0+) = E_CAR_iA(t0-) + w_CAR_i * Dose_CAR_loc` (intratumoral, with carrier liquid volume entering `Q_inj_i(t)` in Step 13).

**b) Systemic blood pools: Circulating effector (`E_CAR_c`) and memory (`E_CAR_mem`)**

Using shared niche factor `f_niche(t)` from Step 18 and explicit 2-way synergy chemo-killing rates `d_CAR_chemo`, `d_mem_chemo` (set `Add_CAR_int = Add_mem_int = 0` if not needed):

```text
d_CAR_chemo(C_vec(t, comp)) = max( 0,
    Sum over q in Set_sub_dyn of [ Add_CAR_q * h_CAR_q(t, comp) ]
  + Sum over q < r in Set_sub_dyn of [ Add_CAR_int_q,r * h_CAR_q(t, comp) * h_CAR_r(t, comp) ] )

d_mem_chemo(C_vec(t, c))    = max( 0,
    Sum over q in Set_sub_dyn of [ Add_mem_q * h_mem_q(t, c) ]
  + Sum over q < r in Set_sub_dyn of [ Add_mem_int_q,r * h_mem_q(t, c) * h_mem_r(t, c) ] )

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

*(Set `k_to_mem = 0` if central memory CAR-T is omitted.)*

**c) Local voxel CAR-T pools: Active (`E_CAR_iA`) and exhausted (`E_CAR_iX`)**

Solid-tumor entry barrier, blood exchange, antigen-driven proliferation, exhaustion, reinvigoration, and neighbor spread:

```text
f_bar_i(t) = exp( -c_ecm_CAR * phi_ecm_i(t) ) * exp( -c_pres_CAR * max(0, P_fluid_i(t) - P_0) )

Influx_CAR_i(t) = k_inf_CAR_i * V_geom_i * f_bar_i(t) * ( 1 + eta_CAR_inf * h_lysis(t, i) ) * E_CAR_c(t)
Efflux_CAR_i(t) = k_eff_CAR_i * E_CAR_iA(t)

Prolif_CAR_i(t) = rho_CAR_loc * phi_crowd_imm_i(t) * ( 1 + g_IL2_CAR * h_IL2(t, i) )
                * ( 1 - eta_dex_CAR * h_dex(t, i) )
                * ( N_CAR_pos_i(t) / (K_prolif_CAR * V_geom_i + N_CAR_pos_i(t)) ) * E_CAR_iA(t)

mu_exh_CAR_i(t) = ( mu_tonic_CAR
                    + mu_ag_exh * ( N_CAR_pos_i(t) / (K_exh_CAR * V_geom_i + N_CAR_pos_i(t)) )
                    + mu_pdl1_CAR * phi_evade_i(t) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                * ( 1 + c_hyp_CAR * ( 1 - h_O2(t, i) ) + c_acid_CAR * h_add_acid(t, i) )

mu_rec_CAR_i(t) = mu_rec_CAR0 * ( 1 + g_rec_PD1_CAR * h_PD1(t, i) + g_rec_IL2_CAR * h_IL2(t, i) )
```

Conservative neighbor-to-neighbor spread (motility + chemotaxis + solid-pressure pushing + carrier fluid advection):

```text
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

Local CAR-T ODEs:

```text
dE_CAR_iA / dt = R_CAR_inj(t, i) + Influx_CAR_i(t) - Efflux_CAR_i(t) + Prolif_CAR_i(t)
               - mu_exh_CAR_i(t) * E_CAR_iA(t) + mu_rec_CAR_i(t) * E_CAR_iX(t)
               - ( d_CAR_loc0 + d_CAR_chemo(C_vec_i(t)) ) * E_CAR_iA(t)
               + CAR_nbr_flux_iA(t)

dE_CAR_iX / dt = mu_exh_CAR_i(t) * E_CAR_iA(t) - mu_rec_CAR_i(t) * E_CAR_iX(t)
               - ( d_CARX_loc0 + d_CAR_chemo(C_vec_i(t)) ) * E_CAR_iX(t)
               + CAR_nbr_flux_iX(t)
```

**d) CAR-T killing hazard (plugs into Step 7)**

For any live state `s` (cancer `clone(s)` or healthy `lineage(s)` if local on-target expression `alpha_CAR(lineage) > 0`):

```text
N_CAR_target_all_i(t) = N_cancer_i(t) + Sum over s in Set_healthy with alpha_CAR(s) > 0 of N_i,s(t)
r_CAR_i(t) = E_CAR_iA(t) / ( N_CAR_target_all_i(t) + eps_T * V_geom_i )
h_CAR(t, i) = ( r_CAR_i(t)^p_car ) / ( r_CAR_i(t)^p_car + r50_car^p_car )

haz_death_CAR_i(s, t) = A_CAR * alpha_CAR(s)
                      * ( 1 - b_pdl1_CAR * p_evade_eff(s) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                      * h_CAR(t, i)
```

where `p_evade_eff(s) = p_evade(clone(s))` for `s in Set_cancer` and `0` for `s in Set_healthy`.

**3. Intuition**

Solid tumors are much harder for CAR-T cells than blood cancers for four reasons captured here: (1) high interstitial pressure and dense collagen block CAR-T entry from blood (`f_bar_i`), which direct intratumoral injection (`R_CAR_inj`) bypasses; (2) chronic antigen exposure, PD-L1, hypoxia, and acid exhaust CAR-T cells (`mu_exh_CAR_i`); (3) clones can lose the target marker (`alpha_CAR = 0`); and (4) off-tumor expression causes systemic organ harm (`Step 15b`) and CRS (`Step 16`). At the same time, sharing `f_niche(t)` explains why pre-infusion lymphodepleting chemo helps CAR-T expand, and CAR-T killing feeds secondary tumor antigens into `Ag_tot(t)` (epitope spreading), waking up natural T cells against CAR-negative clones.

**4. Symbol list for Step 19**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `alpha_CAR(s)` | CAR target antigen expression on clone `clone(s)` or healthy `lineage(s)` | `[0, 1]` |
| `N_CAR_pos_i(t)`, `Ag_CAR_tot(t)` | Local box and global tumor CAR-target-weighted cancer cell counts | `>= 0` |
| `R_CAR(t)`, `R_CAR_sys`, `R_CAR_loc`, `R_CAR_inj`, `w_CAR_i` | Total, IV, total local, per-box CAR-T delivery rates and depot weights | cells/time `>= 0`, `[0, 1]` |
| `Dose_CAR_sys`, `Dose_CAR_loc` | Instantaneous IV and intratumoral CAR-T bolus doses | cells `>= 0` |
| `E_CAR_c(t)`, `E_CAR_mem(t)`, `E_CAR_iA(t)`, `E_CAR_iX(t)` | Circulating effector, central memory, local active, and local exhausted CAR-T pools | cells `>= 0` |
| `r_homeo_CAR`, `r_homeo_mem`, `k_to_mem`, `r_react`, `K_react` | Homeostatic expansion rates, memory conversion rate, reactivation rate, half-max antigen | 1/time `>= 0`, cells `> 0` |
| `d_CAR_c0`, `d_mem_0`, `d_CAR_loc0`, `d_CARX_loc0` | Natural turnover rates of circulating, memory, local active, and local exhausted CAR-T | `> 0` (1/time) |
| `d_CAR_chemo`, `d_mem_chemo`, `Add_CAR_q`, `Add_CAR_int_q,r`, `Add_mem_q`, `Add_mem_int_q,r`, `eta_dex_CAR` | Chemo killing rates (with 2-way synergy) and steroid suppression of CAR-T | `>= 0`, real, `[0, 1]` |
| `f_bar_i`, `c_ecm_CAR`, `c_pres_CAR`, `k_inf_CAR_i`, `k_eff_CAR_i`, `eta_CAR_inf` | Solid-tumor physical barrier, ECM/pressure exclusion, blood entry/exit rates, lysis boost | `(0, 1]`, `>= 0`, 1/(time*vol), 1/time, `>= 0` |
| `Prolif_CAR_i`, `rho_CAR_loc`, `K_prolif_CAR`, `g_IL2_CAR` | Local CAR-T proliferation flux, max rate, half-max target density, IL-2 boost | cells/time, 1/time, cells/vol `> 0`, `>= 0` |
| `mu_exh_CAR_i`, `mu_tonic_CAR`, `mu_ag_exh`, `K_exh_CAR`, `mu_pdl1_CAR`, `eta_PD1_CAR`, `c_hyp_CAR`, `c_acid_CAR` | CAR-T exhaustion rate, tonic/antigen/PD-L1 terms, PD-1 blockade, hypoxia/acid multipliers | 1/time `>= 0`, cells/vol `> 0`, `[0, 1]`, `>= 0` |
| `mu_rec_CAR_i`, `mu_rec_CAR0`, `g_rec_PD1_CAR`, `g_rec_IL2_CAR` | Effective/base CAR-T reinvigoration rates and PD-1/IL-2 recovery boosts | 1/time `>= 0`, `>= 0` |
| `D_CAR`, `D_CARX`, `chi_CAR`, `mu_CAR_adv`, `rf_CAR`, `J_CAR_A_i_to_j`, `J_CAR_X_i_to_j`, `CAR_nbr_flux_iA`, `CAR_nbr_flux_iX` | CAR-T diffusivity, chemotaxis, pressure mobility, fluid drag factor, and face fluxes | len^2/time, `>= 0`, `[0, 1]`, cells/time |
| `r_CAR_i`, `r50_car`, `p_car`, `h_CAR`, `A_CAR`, `b_pdl1_CAR`, `haz_death_CAR_i` | CAR-T-to-target ratio, half-max ratio, Hill exponent, Hill signal, max kill rate, checkpoint shield, death hazard | `>= 0`, `> 0`, `> 0`, `[0, 1]`, 1/time, `[0, 1]` |

---

### Step 20: Physical Interventions (Surgery, Ablation, and Radiotherapy)

**1. What this step does**

This step applies discrete, scheduled physical interventions at specific times: cutting tissue out (surgery), destroying tissue in place (cryoablation / thermal ablation), or delivering fractionated ionizing radiation (radiotherapy).

**2. The equations**

**a) Case A: Surgical resection at time `t_int`**

Target a 3D set of boxes `Set_int` with affected fraction `f_int_i in [0, 1]` (`1` inside resection zone, `0 < f_int_i < 1` along surgical margins for R0/R1 resection):

```text
For every i in Set_int:
  N_i,s(t_int+) ~ Binomial( N_i,s(t_int-), 1 - f_int_i )    (or Round( (1 - f_int_i) * N_i,s(t_int-) ))
  Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX, ECMamt_i, VolDead_i, VolOther_i, Amt_q(t_int-, i) by (1 - f_int_i).
```

Handle the vacated physical space using one of two surgical closure options:
- **Option A1 (Resection cavity retained, default):** Keep boxes active and fill vacated space with seroma/surgical fluid so `V_phys_i(t_int+) = V_geom_i` and `P_fluid_i = P_0`:

```text
V_phys_remaining_i = ( 1 - f_int_i ) * V_phys_i(t_int-).
VolFluid_i(t_int+) = max(VolFluid_min_i, ( 1 - f_int_i ) * VolFluid_i(t_int-) + max( 0, V_geom_i - V_phys_remaining_i))
```

Recompute `V_phys_i(t_int+)`. For any box i in Set_Nc \ Set_loc_q, subtract the excised drug amount `f_int_i * Amt_q(t_int-, i)` from `Amt_q(t_int-, c)` to conserve systemic mass. If fully excised (`f_int_i = 1`), also reclassify i from Set_Nc to Set_Np (`L_vasc_i -> 0`) and subtract `AV_q(i)` from `AV_q(c)`.


- **Option A2 (Sutured / closed excision):** Mark fully excised boxes (`f_int_i = 1`) inactive, subtract their `AV_q(i)` and `Amt_q` from `c` if in `Set_Nc`, and reconnect opposing margin boxes across the stitched seam by updating `Nbr_i`, `Area_ij`, `d_ij`, and `k_diff_q`.

*(Octree merge note: Deleting boxes breaks complete 8-sibling groups touching the stitched seam; lock any incomplete sibling group adjacent to the seam against 8-to-1 merges in Step 14.)*

**b) Case B: In-situ local ablation (cryoablation, RFA, microwave, HIFU) at time `t_int`**

Boxes in `Set_int` stay active; fraction `f_int_i` of live cells are killed in place:

```text
For every i in Set_int and s in Set_live:
  TrueDeath_ablate_i,s ~ Binomial( N_i,s(t_int-), f_int_i )   (or Round( f_int_i * N_i,s(t_int-) ))
  N_i,s(t_int+)        = N_i,s(t_int-) - TrueDeath_ablate_i,s
  Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX by (1 - f_int_i).
```

Feed `TrueDeath_ablate_i,s` with `mode = ablation_necrosis` into `VolDead_inflow_i`, `deathWaterRate_i` (Step 11), `Prod_lysis` (Step 17c), and `Ag_tot` (Step 18a). In lethal core boxes (`f_int_i` near `1`), reclassify `Set_Nc -> Set_Np` (updating `AV_q(c)` and `Amt_q(t, c)`), drop `L_vasc_i` and `k_inf_i` toward `0` (vascular collapse), and leave `ECMamt_i` in place as denatured scaffold.

Immediate post-intervention updates at t_int+:
- Add `TrueDeath_ablate_i,s` into `TrueDeath_i,s(t + dt, mode)` so the next step's `Prod_lysis` (Step 17c) and `Ag_tot` (Step 18a) include these intervention deaths.
- Immediately add `VolDead_inflow_i` to `VolDead_i` and `deathWaterRate_i * dt` to `VolFluid_i`, then recompute `VolCell_i` and `V_phys_i`.

**c) Case C: Fractionated radiotherapy at scheduled fraction times `t_rad`**

Given a 3D voxel radiation dose map `d_rad_i >= 0` (in Gy) across active tumor and healthy-margin boxes `i`:

*1) Oxygen Enhancement Ratio (OER) and state-specific effective biological dose:*

```text
OER_factor_i(t_rad) = ( 1 + (OER_max - 1) * h_O2(t_rad, i) ) / OER_max
d_eff_i,s           = d_rad_i * OER_factor_i(t_rad) * s_rad(s)
```

where `OER_max` is typically `2.5` to `3.0` (hypoxic `Set_Np` cores are 2.5 to 3x more radioresistant), and `s_rad(s) > 0` captures phase, clone, and maturity sensitivity (highest in `G2M`, lowest in `S` and radioresistant/stem-like states).

*2) Prompt irreparable lethal hit (Linear-Quadratic term):*

*(Calibration note: `alpha_rad(s)` and `beta_rad(s)` govern ONLY prompt, irreparable cell death at `t_rad`. Delayed clonogenic death via mitotic catastrophe and apoptosis is resolved afterward by the Markov chain following the `dmg_DNA` jump in part 3 below, so prompt LQ parameters and delayed Markov parameters must be calibrated jointly to avoid double-counting total radiation kill.)*

```text
p_lethal_i,s      = 1 - exp( -( alpha_rad(s) * d_eff_i,s + beta_rad(s) * d_eff_i,s^2 ) )
TrueDeath_rad_i,s ~ Binomial( N_i,s(t_rad-), p_lethal_i,s )
N_i,s_surv        = N_i,s(t_rad-) - TrueDeath_rad_i,s
```

*3) Sub-lethal upward `dmg_DNA` jump for surviving cells:*

```text
mu_dna_i,s = lam_dna1(s) * d_eff_i,s + lam_dna2(s) * d_eff_i,s^2
jump_max   = max_DNA - dmg_DNA(s)
```

If `jump_max = 0`, all `N_i,s_surv` remain at `max_DNA`. If `jump_max > 0`, compute normalized truncated-Poisson jump probabilities for `jump_r = 0, 1, ..., jump_max`:

```text
p_jump_i,s(jump_r)   = exp( -mu_dna_i,s ) * ( mu_dna_i,s^jump_r / jump_r! )   for jump_r = 0, ..., jump_max - 1
p_jump_i,s(jump_max) = 1 - Sum over jump_r = 0 to (jump_max - 1) of p_jump_i,s(jump_r)

( J_rad_i,s,0, ..., J_rad_i,s,jump_max ) ~ Multinomial( N_i,s_surv, ( p_jump_i,s(0), ..., p_jump_i,s(jump_max) ) )
```
*(Compute count-weighted `cellSize_i,s_jump` simultaneously from pre-radiation `cellSize_i,s(t_rad-)` across all source states `s` jumping into `s_jump`, including cells staying at `jump_r = 0`, so update order cannot bias cell volumes.)*

Move each `J_rad_i,s,jump_r` immediately into state `s_jump` with `dmg_DNA(s_jump) = dmg_DNA(s) + jump_r` (keeping `dmg_phys`, `phase`, `clone`/`lineage`, `mat` unchanged; update `cellSize_i,s_jump` by count-weighted average if cell sizes differ). Feed `TrueDeath_rad_i,s` with `mode = rad_death` into Steps 11, 17c, and 18a. Standard fractionated doses (~1.8 to 2.5 Gy) keep vessels open (`Set_Nc` stays intact, enabling reoxygenation and immune entry; optional vascular injury applies only for ultra-high single-fraction SBRT > 8 to 10 Gy).

*4) Continuous immune pools and Organ-at-Risk (OAR) radiation impulses:*

```text
For each local immune pool Pool_i in {Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX} in box i:
  d_eff_i,Pool       = d_rad_i * OER_factor_i(t_rad)
  Pool_i(t_rad+)     = Pool_i(t_rad-) * exp( -( alpha_rad_Pool * d_eff_i,Pool + beta_rad_Pool * d_eff_i,Pool^2 ) )

For each slow organ org receiving equivalent beam dose d_rad_org >= 0:
  Dmg_org(t_rad+)    = Dmg_org(t_rad-) + kap_rad_org * ( alpha_rad_org * d_rad_org + beta_rad_org * d_rad_org^2 )

For each Friberg tissue u intersected by beam dose d_rad_u >= 0:
  Stem_u(t_rad+)     = Stem_u(t_rad-) * exp( -( alpha_rad_u * d_rad_u + beta_rad_u * d_rad_u^2 ) )
```
Immediate post-intervention updates at t_rad+:
- Add `TrueDeath_rad_i,s` into `TrueDeath_i,s(t + dt, mode)` so the next step's `Prod_lysis` (Step 17c) and `Ag_tot` (Step 18a) include these intervention deaths.
- Immediately add `VolDead_inflow_i` to `VolDead_i` and `deathWaterRate_i * dt` to `VolFluid_i`, then recompute `VolCell_i` and `V_phys_i`.

**3. Intuition**

Surgery physically removes tissue (leaving either a fluid-filled cavity or a stitched seam and possible microscopic leftover margin cells). Ablation kills cells in place and collapses vessels, flooding the area with dead debris and immune alarms. Radiotherapy works completely differently: it mainly breaks DNA (`dmg_DNA`), hits oxygenated `G2M` cells much harder than hypoxic `S`-phase cells, and relies on repeated small daily doses so healthy margin cells can repair `dmg_DNA` faster between fractions while killing the outer rim lets oxygen penetrate deeper into the core (reoxygenation).

**4. Symbol list for Step 20**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `t_int`, `t_rad`, `Set_int`, `f_int_i` | Scheduled surgery/ablation time, radiation fraction time, targeted box set, affected fraction | time, time, box set, `[0, 1]` |
| `TrueDeath_ablate_i,s`, `TrueDeath_rad_i,s` | Integer cell deaths caused instantaneously by ablation or prompt radiation hit | integer `>= 0` |
| `d_rad_i`, `d_rad_org`, `d_rad_u` | Radiation dose delivered at `t_rad` to box `i`, slow organ `org`, and Friberg tissue `u` | Gy `>= 0` |
| `OER_max`, `OER_factor_i`, `s_rad(s)`, `d_eff_i,s` | Max oxygen enhancement ratio, local OER factor, state radiosensitivity, effective dose | `> 1`, `(0, 1]`, `> 0`, Gy `>= 0` |
| `alpha_rad(s)`, `beta_rad(s)`, `p_lethal_i,s`, `N_i,s_surv` | Linear-Quadratic prompt lethal parameters, prompt kill probability, surviving cell count | 1/Gy, 1/Gy^2, `[0, 1]`, integer `>= 0` |
| `lam_dna1(s)`, `lam_dna2(s)`, `mu_dna_i,s`, `jump_r`, `jump_max`, `p_jump_i,s`, `J_rad_i,s,jump_r` | Sub-lethal DNA-break rates, expected jumps, jump size/headroom, truncated-Poisson probs, jumping cell counts | `>= 0`, integer `>= 0`, `[0, 1]`, integer `>= 0` |
| `alpha_rad_Pool`, `beta_rad_Pool`, `kap_rad_org`, `alpha_rad_org`, `beta_rad_org`, `alpha_rad_u`, `beta_rad_u` | Linear-Quadratic radiation sensitivity parameters for immune pools, slow organs, and Friberg stem cells | `>= 0` |

---

### Step 21: Order of Calculations Inside One Time Step

**1. What this step does**

This step locks the exact execution sequence inside one discrete step `[t, t + dt]` so there are zero circular dependencies between PK transport, immune ODEs, fluid pressure, Markov cell transitions, cell migration, interventions, and octree mesh updates.

**2. The equations**

```text
EXECUTION ORDER FOR ONE STEP [t, t + dt]:

Step 0 (Mechanical Pressures, Crowding, and Conservative Fluid Fluxes at time t):
  1. Using known volumes at time t, compute phi_solid_i(t), phi_crowd_i(s, t), phi_crowd_imm_i(t),
     P_solid_i(t) (Step 12), and P_fluid_i(t) (Step 13).
  2. Compute raw Starling/lymphatic/Darcy fluxes, apply symmetric outflow limiter beta_fl_i,
     add external injection carrier fluid Q_inj_i(t), and obtain netFluidEx_i(t) and
     Q_fl_i_to_j, Q_vasc_eff_i, Q_lymph_eff_i (Step 13).

Step 1 (Continuous PK, Systemic Toxicity, Immune, and CRS ODEs over [t, t + dt]):
  1a. Linear PK ODEs: Using start-of-step Dmg_org(t), N_i,s(t), h_O2(t, i), previous step's
      TrueDeath_i,s(t, mode), and the fresh Step 0 fluid fluxes (held quasi-static):
      - Update k_elim_q(t), k_bind_q(i), Prod_q(t, i) (MMP, acid, lysis, local prodrug), and Ag_tot(t).
      - Integrate the linear PK ODEs (Steps 9, 10, 17) over [t, t + dt] to obtain C_q(u, i).
  1b. Jointly Coupled Toxicity, Immune, and CRS ODEs: Driven by C_q(u, i) from Step 1a and
      Step 0 crowding/pressures/fluxes, integrate the coupled continuous ODE system
      (Stem_u, Tr_u, W_u, Dmg_org, Mac_i, E_c, E_iA, E_iX, E_CAR_c, E_CAR_mem, E_CAR_iA, E_CAR_iX, C_CRS)
      jointly over [t, t + dt] (Steps 11, 15, 16, 18, 19).

Step 2 (Local Markov Cell Fate and Physical Volume Updates):
  1. Using C_q(u, i) on [t, t + dt], phi_crowd_i(s, t), and Step 1b immune trajectories,
     compute Stage 1/2/3 transition probabilities Trans_i(s, s_next) (Steps 6 and 7).
  2. Draw Multinomial transition counts Count_i(s, :) to obtain N_i,s_local(t + dt),
     Birth_i,s, DivParent_i,s, and TrueDeath_i,s(t + dt, mode) (Step 8).
  3. Compute VolDead_inflow_i, deathWaterRate_i, and updated VolDead_i(t + dt) (Step 11.4).
  4. Update ECMamt_i(t + dt) and VolECM_i(t + dt) (Step 11.2).
  5. Compute dV_mitosis_water_i, apply the VolFluid_min_i swelling cap alpha_swell_i to finalize
     cellSize_i,s(t + dt) and cellWaterShift_i(t), and update VolFluid_i(t + dt) (Step 11.1, 11.3).

Step 3 (Spatial Cell Migration and Final Step Volumes):
  1. Compute active crawling + solid-pressure pushing rates r_mig_ij,s(t) (Step 12; using sub-steps
     dt_sub if required by the finest-box CFL stability condition).
  2. Draw Binomial/Multinomial fluxes F_mig_i_to_j,s(t), update N_i,s(t + dt), and apply the
     count-weighted cellSize_i,s update so cellular volume is conserved across faces (Step 12).
  3. Recompute VolCell_i(t + dt) (including updated Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX)
     and final V_phys_i(t + dt) (Step 11).

Step 4 (Scheduled Physical Interventions, if any occur at t + dt):
  - Apply Case A (Surgery), Case B (Ablation), or Case C (Radiotherapy) impulse operators (Step 20).

Step 5 (Adaptive Octree Grid Maintenance and Margin Buffer Check):
  1. Compute Dissim_ij and Het_i; run 1-to-8 splits first, then 8-to-1 merges (Step 14).
  2. If cancer cells approach the outer boundary of D_domain, append new healthy-margin boxes.
  3. Advance t <- t + dt and repeat until t = T.
```

**3. Intuition**

In a coupled biological system, almost everything affects everything else: drug levels change cell deaths, cell deaths change lysis signals and debris volume, debris volume changes fluid pressure, and fluid pressure changes drug drag. Fixing this strict causal sequence (with lagged death counts feeding Step 1a production rates and quasi-static fluid fluxes feeding PK) breaks every circular loop cleanly, keeps the PK ODEs linear inside each step, and preserves exact mass, volume, and integer cell conservation at every tick of the clock.

**4. Symbol list for Step 21**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `t`, `dt`, `T` | Current simulation time, outer discrete time step size, and total simulation horizon | time `>= 0`, `> 0`, `> 0` |
| `u` (inside integrals) | Dummy continuous time variable inside `[t, t + dt]` | `[t, t + dt]` |


---

## Parameter Overview

Because this model links cellular transitions, 3D tissue mechanics, whole-body drug transport, organ toxicity, and immune dynamics, it contains a large number of parameters. To make future calibration organized rather than chaotic, we group all parameters into seven main families based on what they control and where their values come from.

### Parameter Families and Data Sources

| Parameter Family | Examples of Symbols | Primary Source | Difficulty to Measure |
| :--- | :--- | :--- | :--- |
| **1. Geometry, Perfusion, and Initial Tissue Map** | `V_cell_tumor`, `V_geom_i`, `Set_Nc`, `Set_Np`, `VolECM_i`, `VolDead_i`, `Img_i`, `Perfusion_scan` | Patient MRI/CT perfusion scans and baseline histology biopsies | Low to Medium |
| **2. Single-Cell State Rates, Drug PD, and Radiation Response** | `haz0`, `Beta_mult`, `Beta_int`, `Add_haz`, `Add_int`, `EC50_q`, `hill_q`, `baseCellSize_s`, `beta_vol_s,q`, `tau_vol_s`, `alpha_rad`, `beta_rad`, `s_rad`, `lam_dna1`, `lam_dna2` | Parallel lab experiments on the patient's own biopsy cells (cell cultures, 3D organoids, dose-response and time-lapse assays) | Medium (high experimental volume, but directly measurable in lab) |
| **3. Cellular Secretion, Motility, and Death Modes** | `ecmProd_s`, `p_mmp_s`, `p_acid_s`, `g_hyp_acid_s`, `gamma_debris`, `sigma_lysis`, `sigma_sasp_s`, `D_mot_s`, `c_ecm_mig_s`, `chi_mig_s,q` | Patient cell assays (microfluidic migration chambers, metabolic/acid assays, microscopy of apoptosis vs. necrosis) | Medium |
| **4. Systemic PK, Metabolites, and Organ Toxicity** | `AV_q`, `k_elim_q0`, `psi_liver_q`, `psi_kidney_q`, `frac_met`, `k_tr_u`, `k_circ_u`, `gamma_u`, `kap_org_q`, `k_rep_org`, `W_u0` | Clinical pharmacology literature, population PK/PD tables, and patient blood tests (blood counts, liver/kidney panels) | Low to Medium (well studied in clinical oncology) |
| **5. Tissue Mechanics and Transport Coupling** | `K_solid`, `K_fluid`, `phi_0`, `phi_max_i`, `gamma_p`, `mu_adv_s`, `kappa_fl_0`, `c_perm`, `L_vasc_i`, `L_lymph_i`, `K_part_q`, `D_eff_q_i`, `rf_q`, `rf_vasc_q` | Literature biomechanics priors, MRI elastography / diffusion-weighted MRI, and indirect fitting to tumor growth curves | Hard (difficult to measure directly inside a living patient) |
| **6. In-Vivo Immune, CAR-T, and CRS Parameters** | `alpha_imm`, `p_evade`, `alpha_CAR`, `A_imm`, `A_CAR`, `k_inf_i`, `mu_exh_0`, `mu_tumor_exh`, `c_ecm_CAR`, `c_pres_CAR`, `sigma_CRS`, `eta_toci`, `kap_irAE_org` | Partial lab co-culture assays (killing assays, flow cytometry for PD-L1 and CAR targets) combined with clinical immunology priors | Hard (immune trafficking and systemic CRS cannot be recreated fully in a dish) |
| **7. Numerical and Adaptive Grid Controls** | `dt`, `dt_sub`, `V_min_box`, `V_max_box`, `Het_split`, `Dissim_merge`, `w_comp`, `w_dens`, `w_conc`, `tol_loc_q` | Chosen by the modeler for numerical accuracy and compute speed (not biological unknowns) | Chosen directly (not fitted) |

### Summary of Practical Parameter Acquisition

- **From patient imaging and biopsies (Step 1 to 4):** Tumor shape, necrotic core location, initial cell density, clone proportions at biopsy points, well-perfused vs. poorly perfused zones (`Set_Nc`, `Set_Np`), initial ECM and debris fractions, and baseline blood counts (`W_u0`, `Dmg_org(0)`).
- **From parallel experiments on the patient's own cells:** Clone-specific division, death, damage, repair, senescence, and swelling curves across different single drugs, drug pairs, oxygen levels, and radiation doses. This is the core reason the model accepts a large parameter count: patient-derived organoids and high-throughput parallel assays can measure cellular drug responses directly for one patient.
- **Hardest to measure directly:** Live 3D tissue stiffness (`K_solid`, `K_fluid`), interstitial permeability (`kappa_fl_0`), in-vivo T-cell and CAR-T vascular entry rates (`k_inf_i`, `k_inf_CAR_i`), solid-tumor exhaustion rates inside hypoxic cores, and rare mutation probabilities (`mutation` Stage 2/3 tables). These will rely on literature-based Bayesian priors, parameter sharing across related states, sparsity rules (setting negligible interactions to `0`), and global sensitivity analysis to identify which parameters actually move clinical predictions.

---

## What Is Not Finished Yet (Planned Work)

This document defines the complete forward simulation model. The following six components are NOT finished yet and form the planned next phase of the project:

1. **Parameter estimation pipeline:** Designing the statistical fitting workflow to infer patient-specific parameters from multi-region biopsies, parallel ex-vivo drug assays, blood panels, and baseline scans, including structural and practical identifiability checks.
2. **Online updating after new clinical scans:** Building an observation model linking hidden 3D voxel states to coarse follow-up measurements (repeat MRI/CT scans, circulating tumor DNA, and blood counts), paired with a sequential Bayesian filter to update both hidden grid states and patient parameters as treatment progresses. This also includes recalibrating piecewise-constant perfusion maps (`Set_Nc`, `Set_Np`, `K_part_q`, `D_eff_q_i`) and updating tissue volumes (`VolCell_i`, `VolECM_i`, `VolFluid_i`, `VolDead_i`) whenever a new scan arrives.
3. **Optimization function for treatment schedules:** Formalizing the clinical objective function and stochastic control algorithm (for Goals 1, 2, and 4) to optimize drug doses, multi-drug timing, IV vs. intratumoral injection sites and weights (`w_inj_q,i`, `w_CAR_i`), radiotherapy fractionation (`d_rad_i`), rescue drug timing (`toci`, `dex`), and surgery/ablation timing subject to organ safety bounds (`W_u >= W_u_crit`, `Dmg_org <= Dmg_org_max`, `C_CRS_eff <= C_CRS_max`). The objective will account for stochastic risk (such as minimizing the probability of resistant-clone escape, not only average tumor size).
4. **Literature-based Bayesian priors for per-patient parameters:** Compiling realistic prior distributions from published oncology, PK/PD, Friberg myelosuppression, radiobiology, and immunology studies so hard-to-measure parameters stay well-behaved when patient data are limited, alongside formal parameter sharing and sparsity rules.
5. **A smaller reduced model for proofs and error bounds:** Constructing a stripped-down, mathematically tractable version of this framework (mean-field dynamics, fixed non-adaptive grid, small set of cell states, and fewer coupled ODEs) to prove stability, convergence, and formal error bounds rigorously.
6. **Error propagation from biopsy sampling and Imaging-Guided Co-kriging:** Writing out the explicit mathematical formulation of the compositional Imaging-Guided Co-kriging estimator at `t = 0`, comparing chord vs. radial biopsy designs, mathematically comparing the global scaling estimator (`N_est_cancer_global`) against the grid-summed estimator (`N_est_cancer_grid`), and quantifying how initial spatial sampling uncertainty propagates into final treatment predictions.

---

## Known Limits and Simplifications

Every mathematical model trades some realism for clarity and speed. The main known limits and deliberate simplifications in this draft are:

- **Localized solid mass scope only:** The model applies to a single, well-defined localized solid tumor mass and its surrounding healthy margin. It does not model blood cancers, distant metastatic spread to other organs, diffuse boundary-free tumors, or specialized blood-brain barrier transport needed for primary brain tumors.
- **Piecewise-constant blood vessel map between scans:** Real tumors grow new blood vessels (angiogenesis) and compress existing vessels continuously. Here, the perfusion split (`Set_Nc`, `Set_Np`), apparent distribution volumes (`AV_q`), and tissue diffusivities (`D_eff_q_i`) stay fixed between clinical scans (except for sudden vascular collapse during surgery or local ablation) and are recalibrated when new scans arrive.
- **Small-step single-jump and operator-splitting assumptions:** The Markov transition probabilities in Step 7 assume the time step `dt` is small enough (`HazTot_i * dt << 1`) that a cell makes at most one state-changing event per step. Running local Markov transitions before spatial migration (Step 12) assumes a cell rarely changes state and crosses a box face in the same step.
- **Quasi-static rates inside each step:** Organ-dependent clearance (`k_elim_q`), cellular drug binding (`k_bind_q`), endogenous production rates (`Prod_q`), mechanical crowding (`phi_crowd_i`), and fluid fluxes (`Q_fl_i_to_j`) are held constant across each single step `[t, t + dt]` using start-of-step values (and the previous step's death counts). This keeps the PK ODEs linear and breaks circular feedback loops, but requires small `dt` during rapid changes.
- **Simplified solid mechanics:** Solid mechanical pressure `P_solid_i` is modeled as an isotropic scalar function of packing fraction rather than a full 3D poroelastic stress-strain tensor (ignoring shear stress and anisotropic fiber direction). Both `VolECM_i` and `VolDead_i` are treated as stationary inside their boxes; in a completely dead core with zero live cells, elevated solid pressure relaxes only as macrophages or autolysis clear `VolDead_i`.
- **Linear uptake and metabolic conversion defaults:** Cellular binding (`k_bind_q * Amt_q`) and systemic parent-to-metabolite conversion (`frac_met * k_elim_r * Amt_r`) are written in linear first-order form, which holds below enzyme or receptor saturation. At high doses or receptor-saturating antibody levels (TMDD), saturable Michaelis-Menten terms must replace them as noted in Steps 9 and 17.
- **Lumped microenvironment signals and continuous immune pools:** Hundreds of real cellular secretions are compressed into three functional fields (`MMP`, `acid`, `lysis`). Macrophages, endogenous T cells, and CAR-T cells are modeled as continuous ODE counts rather than discrete integer stochastic agents, which is accurate at moderate-to-high immune counts but ignores single-cell randomness when only a few immune cells are present.
- **Volume accounting approximations during division and non-dividing state jumps:** Newly born daughter cells draw water fraction `f_water_div` from free interstitial fluid (if a rare division burst exceeds available free water, daughters start slightly smaller until fluid refills). Small volume jumps from non-dividing state changes between states with different `baseCellSize_s` are not yet separately coupled to fluid balance.
- **Black-box initialization and numerical stiffness:** Imaging-Guided Co-kriging at `t = 0` is left as a black box in this draft. In addition, refining octree boxes deeply tightens the explicit CFL time-step limit by 4x per refinement level, requiring small `dt` or mechanical/fluid sub-stepping (`dt_sub`).
- **Large parameter space:** As stated in the disclaimer at the top, fitting the full unreduced model requires dense patient-specific data and strong regularization or sensitivity-guided reduction before routine clinical deployment.

---

## Master Symbol Table

Every symbol below has ONE unique meaning across the entire document. Symbols are listed in alphabetical order (ignoring capitalization).

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `A_CAR` | Maximum CAR-T-mediated cell death hazard rate | `>= 0` (1 / time) |
| `A_imm` | Maximum endogenous T-cell-mediated cell death hazard rate | `>= 0` (1 / time) |
| `Add_CAR_int_q,r` | 2-way chemo interaction parameter for CAR-T cell killing | real number |
| `Add_CAR_q` | Single-drug maximum chemo kill rate on active/exhausted CAR-T cells | `>= 0` (1 / time) |
| `Add_E_int_q,r` | 2-way chemo interaction parameter for endogenous T-cell lymphodepletion | real number |
| `Add_E_q` | Single-drug maximum chemo kill rate on endogenous T cells | `>= 0` (1 / time) |
| `Add_haz(s, e1, q)` | Maximum direct additive hazard rate of event `e1` from state `s` induced by substance `q` | `>= 0` (1 / time) |
| `Add_int(s, e1, q, r)` | 2-way additive interaction between substances `q` and `r` on `(s, e1)` | real number |
| `Add_Mac_int_q,r` | 2-way chemo interaction parameter for macrophage killing | real number |
| `Add_Mac_q` | Single-drug maximum chemo kill rate on macrophages | `>= 0` (1 / time) |
| `Add_mem_int_q,r` | 2-way chemo interaction parameter for memory CAR-T cell killing | real number |
| `Add_mem_q` | Single-drug maximum chemo kill rate on memory CAR-T cells | `>= 0` (1 / time) |
| `Ag_CAR_tot(t)` | Global CAR-target-weighted cancer cell burden across all active boxes | `>= 0` (cells) |
| `Ag_tot(t)` | Global immunogenic tumor antigen presentation rate driving T-cell priming | `>= 0` (antigen-cells / time) |
| `Ag_vac_sys(t)` | External systemic cancer vaccine antigen priming signal | `>= 0` (antigen-cells / time) |
| `alpha_CAR(s)` | CAR target antigen expression on cancer clone `clone(s)` or healthy `lineage(s)` | `[0, 1]` |
| `alpha_CAR_org` | Low healthy-organ expression level of the CAR target antigen | `[0, 1]` |
| `alpha_imm(clone)` | Endogenous immune visibility (antigenicity) of cancer clone (`0` for `Set_healthy`) | `>= 0` |
| `alpha_rad(s)` | Linear (single-track) prompt lethal radiation sensitivity of cell state `s` | `>= 0` (1 / Gy) |
| `alpha_rad_org` | Linear radiation damage sensitivity of slow organ `org` | `>= 0` (1 / Gy) |
| `alpha_rad_Pool` | Linear radiation kill sensitivity of local continuous immune pool `Pool` | `>= 0` (1 / Gy) |
| `alpha_rad_u` | Linear radiation kill sensitivity of Friberg stem cells in tissue `u` | `>= 0` (1 / Gy) |
| `alpha_swell_i` | Swelling cap factor in box `i` keeping `VolFluid_i >= VolFluid_min_i` | `[0, 1]` |
| `Amt_q(t, comp)` | Total amount (moles or mass) of substance `q` in PK compartment `comp` | `>= 0` |
| `Area_ij` | Fixed shared face area between neighboring grid boxes `i` and `j` | area `> 0` |
| `AV_q(comp)` | Apparent volume of distribution of substance `q` in PK compartment `comp` | volume `> 0` |
| `b` | Index of an individual biopsy sample (`1, 2, ..., n_biop`) | positive integer |
| `b_adj` | Fold-boost in local antigen presentation from an intratumoral vaccine adjuvant | `>= 0` |
| `b_apc` | Maximum fold-boost in antigen presentation provided by local macrophages | `>= 0` |
| `b_evade` | Strength with which tumor checkpoint evasion shields cancer cells from T-cell kill | `[0, 1]` |
| `b_mac_crs` | Macrophage amplification factor for CRS cytokine release | `>= 0` |
| `b_pdl1_CAR` | Strength with which tumor checkpoint evasion suppresses CAR-T killing | `[0, 1]` |
| `baseCellSize_s` | Baseline average individual cell volume of state `s` under reference conditions | volume `> 0` |
| `beta_deg_q` | Modulator sensitivity of ECM degradation to substance `q != MMP` | real number |
| `beta_fl_i` | Symmetric outgoing fluid flux limiter factor for box `i` | `[0, 1]` |
| `Beta_int(s, e1, q, r)` | 2-way multiplicative interaction (synergy > 0, antagonism < 0) between `q` and `r` | real number |
| `Beta_mult(s, e1, q)` | Multiplicative hazard sensitivity of `(s, e1)` to substance `q` | real number |
| `beta_rad(s)` | Quadratic (two-track) prompt lethal radiation sensitivity of cell state `s` | `>= 0` (1 / Gy^2) |
| `beta_rad_org` | Quadratic radiation damage sensitivity of slow organ `org` | `>= 0` (1 / Gy^2) |
| `beta_rad_Pool` | Quadratic radiation kill sensitivity of local continuous immune pool `Pool` | `>= 0` (1 / Gy^2) |
| `beta_rad_u` | Quadratic radiation kill sensitivity of Friberg stem cells in tissue `u` | `>= 0` (1 / Gy^2) |
| `beta_vol_s,q` | Cell swelling/shrinkage sensitivity of state `s` to substance `q` | real number |
| `Biop_b` | Recorded spatial and cellular data tuple for biopsy sample `b` | tuple |
| `Biop_data` | Full collection of all spatially tagged biopsy records at `t = 0` | set of tuples |
| `Birth_i,s(t2)` | Count of new daughter cells of state `s` born inside tuples in box `i` | integer `>= 0` |
| `c` | Central PK compartment (blood plasma, well-perfused organs, and `Set_Nc`) | compartment label |
| `c_acid_CAR` | Acidosis exhaustion amplification factor for CAR-T cells | `>= 0` |
| `c_acid_exh` | Acidosis exhaustion amplification factor for endogenous T cells | `>= 0` |
| `c_car_bbb_org` | CNS injury amplification when CAR-T cells cross a CRS-disrupted blood-brain barrier | `>= 0` |
| `c_ctla_org` | Single-agent anti-CTLA-4 autoimmune irAE injury weight on organ `org` | `>= 0` |
| `c_dual_org` | Dual anti-CTLA-4 + anti-PD-1 synergy weight for autoimmune irAE on organ `org` | `>= 0` |
| `c_ecm_adv` | Physical ECM pushing-resistance coefficient scaling mu_adv_s | `>= 0` |
| `c_ecm_CAR` | Physical ECM barrier hindrance coefficient for CAR-T entry and movement | `>= 0` |
| `c_ecm_mig_s` | Physical ECM hindrance coefficient slowing active crawling of state `s` | `>= 0` |
| `c_ecm_T` | Physical ECM barrier hindrance coefficient for endogenous T-cell entry and movement | `>= 0` |
| `c_hyp_CAR` | Hypoxia exhaustion amplification factor for CAR-T cells | `>= 0` |
| `c_hyp_exh` | Hypoxia exhaustion amplification factor for endogenous T cells | `>= 0` |
| `c_non` | Central PK compartment excluding the tumor | compartment label |
| `c_pd1_org` | Single-agent anti-PD-1/PD-L1 autoimmune irAE injury weight on organ `org` | `>= 0` |
| `c_perm` | Sensitivity of hydraulic fluid permeability to solid packing fraction | `>= 0` |
| `c_phag` | Maximum dead-cell volume cleared per macrophage per unit time | vol / (cell*time) `> 0` |
| `c_pres_CAR` | Fluid-pressure exclusion sensitivity blocking CAR-T extravasation from blood | `>= 0` (1 / pressure) |
| `C_CRS(t, c)` | Raw systemic inflammatory CRS cytokine concentration in blood `c` | concentration `>= 0` |
| `C_CRS_eff(t, c)` | Effective tissue-damaging CRS level after tocilizumab receptor blockade | concentration `>= 0` |
| `C_CRS_max` | Clinical safety ceiling on effective CRS level | concentration `> 0` |
| `C_homeo_q` | Clamped physiological blood concentration for Category 2 or Category 3 substance `q` | concentration `>= 0` |
| `C_q(t, comp)` | Concentration of substance `q` in compartment `comp` (`Amt_q / AV_q`) | concentration `>= 0` |
| `C_ref_q` | Reference concentration of substance `q` defining `baseCellSize_s` | concentration `>= 0` |
| `C_vec_i(t)` | Vector of all local substance concentrations in grid box `i` | vector `>= 0` |
| `CAR_nbr_flux_iA(t)` | Net conservative neighbor flux of active CAR-T cells into box `i` | cells / time |
| `CAR_nbr_flux_iX(t)` | Net conservative neighbor flux of exhausted CAR-T cells into box `i` | cells / time |
| `cellEffect_i,s(t)` | Log-scale substance effect on target cell volume of state `s` in box `i` | real number |
| `cellSize_CAR` | Average individual physical volume of a CAR-T cell | volume `> 0` |
| `cellSize_i,s(t)` | Current average individual physical volume of state `s` in box `i` | volume `> 0` |
| `cellSize_Mac` | Average individual physical volume of a macrophage | volume `> 0` |
| `cellSize_T` | Average individual physical volume of an endogenous T cell | volume `> 0` |
| `cellWaterShift_i(t)` | Net rate of water moving from free interstitial fluid into swelling cells | volume / time |
| `chi_CAR` | Chemotactic sensitivity of active CAR-T cells toward `h_lysis` | `>= 0` |
| `chi_mig_s,q` | Chemotactic crawling sensitivity of state `s` to substance `q` | real number |
| `chi_T` | Chemotactic sensitivity of active endogenous T cells toward `h_lysis` | `>= 0` |
| `clone` | Dominant cancer genetic mutation combination label | element of `Set_clones` |
| `comp_org`, `comp_u` | PK compartment (`c` or `p_body`) driving toxicity in organ `org` or Friberg tissue `u` | compartment label |
| `Conv_nbr_q(t, i)` | Upwind neighbor-to-neighbor convective solute flux of `q` into box `i` | amount / time |
| `Conv_vl_q(t, i)` | Upwind transvascular and lymphatic convective solute flux of `q` into box `i` | amount / time |
| `Count_i(s, s_next)` | Integer number of cells in box `i` jumping from `s` to `s_next` in `[t1, t2]` | integer `>= 0` |
| `d_CAR_c0`, `d_CAR_loc0`, `d_CARX_loc0` | Natural turnover/death rates of blood, local active, and local exhausted CAR-T cells | `> 0` (1 / time) |
| `d_CAR_chemo`, `d_mem_chemo` | Chemo-induced killing rates of effector and memory CAR-T cells | `>= 0` (1 / time) |
| `d_comp_ij(t)` | Total Variation distance between cell-state proportions of neighbors `i` and `j` | `[0, 1]` |
| `d_conc_ij(t)` | Maximum weighted Hill-response difference between neighbors `i` and `j` | `[0, 1]` |
| `d_dens_ij(t)` | Physical volume-fraction dissimilarity between neighbors `i` and `j` | `[0, 1]` |
| `d_E0`, `d_E_loc0`, `d_EX_loc0` | Natural turnover/death rates of blood, local active, and local exhausted T cells | `> 0` (1 / time) |
| `d_E_chemo` | Chemo-induced lymphodepletion rate of endogenous T cells | `>= 0` (1 / time) |
| `d_eff_i,s` | Oxygen- and state-scaled effective biological radiation dose in box `i` | Gy `>= 0` |
| `d_ij` | Fixed center-to-center distance between neighboring boxes `i` and `j` | length `> 0` |
| `d_Mac0`, `d_Mac_chemo` | Natural turnover rate and chemo-induced death rate of macrophages | `> 0`, `>= 0` (1 / time) |
| `d_mem_0` | Natural turnover rate of circulating central memory CAR-T cells | `> 0` (1 / time) |
| `d_min` | Smallest active octree box side length (governs CFL stability) | length `> 0` |
| `d_rad_i`, `d_rad_org`, `d_rad_u` | Radiation dose delivered at `t_rad` to box `i`, slow organ `org`, and tissue `u` | Gy `>= 0` |
| `D_CAR`, `D_CARX` | Active and exhausted CAR-T cell tissue diffusivities | length^2 / time `>= 0` |
| `D_domain` | Full 3D simulated spatial domain (tumor plus healthy margin) | 3D region in `R^3` |
| `D_eff_q_i`, `D_eff_q_ij` | Effective diffusivity of substance `q` in box `i`, and harmonic mean across face `(i, j)` | length^2 / time `> 0` |
| `D_margin(0)` | Initial surrounding healthy-tissue buffer region at `t = 0` | 3D region in `R^3` |
| `D_mot_s` | Active crawling motility coefficient of integer cell state `s` | length^2 / time `>= 0` |
| `D_T`, `D_TX` | Active and exhausted endogenous T-cell tissue diffusivities | length^2 / time `>= 0` |
| `D_tumor(0)` | Initial 3D tumor mass region segmented from imaging at `t = 0` | 3D region in `R^3` |
| `Death_out_i,s(t2)` | Count of state `s` cells lost to true death or replaced as dividing parents | integer `>= 0` |
| `deathWaterRate_i(t)` | Rate of intracellular water released into free fluid by dying cells | volume / time `>= 0` |
| `dh_q(t, i)` | Centered Hill shift `h_q(t, i) - h_ref_q` for multiplicative hazard modulation | `[-1, 1]` |
| `Dissim_ij(t)` | Weighted composite dissimilarity between neighbor boxes `i` and `j` | `[0, 1]` |
| `Dissim_merge` | Maximum pairwise dissimilarity allowed for 8-to-1 octree merging (`< Het_split`) | `(0, 1)` |
| `DivParent_i,s(t2)` | Count of state `s` parent cells that divided in box `i` during `[t1, t2]` | integer `>= 0` |
| `dmg_DNA`, `dmg_phys` | Discrete DNA damage level and discrete physical/membrane damage level | integers `0..max_DNA`, `0..max_phys` |
| `Dmg_org(t)`, `Dmg_org_max` | Current functional damage index of slow organ `org`, and clinical failure ceiling | `>= 0`, `> 0` |
| `Dose_CAR_loc`, `Dose_CAR_sys` | Instantaneous intratumoral and IV CAR-T bolus doses | cells `>= 0` |
| `Dose_q` | Total amount of substance `q` delivered in an instantaneous local bolus | amount `>= 0` |
| `dt`, `dt_sub` | Outer discrete simulation time step, and mechanical/fluid sub-step size | time `> 0` |
| `dV_avail_i`, `dV_fluid_pre_i` | Free fluid available above floor for swelling, and pre-mitosis/swelling free fluid | volume `>= 0` |
| `dV_mitosis_raw_i`, `dV_mitosis_water_i` | Raw net new cellular volume from division, and capped mitotic water draw | volume `>= 0` |
| `e1`, `e2` | Stage 1 macro-event label and Stage 2 conditional outcome label | discrete labels |
| `E_c(t)`, `E_c0` | Systemic tumor-reactive endogenous T-cell pool in blood, and healthy baseline | cells `>= 0`, `> 0` |
| `E_CAR_c(t)`, `E_CAR_mem(t)` | Circulating effector and central memory CAR-T cell pools in blood | cells `>= 0` |
| `E_CAR_iA(t)`, `E_CAR_iX(t)` | Local active and exhausted CAR-T cell counts inside box `i` | cells `>= 0` |
| `E_crs_u` | Maximum CRS-driven bone-marrow suppression weight on Friberg lineage `u` | `[0, 1]` |
| `E_iA(t)`, `E_iX(t)` | Local active and exhausted endogenous T-cell counts inside box `i` | cells `>= 0` |
| `E_inhib_u(t)`, `E_kill_u(t)` | Fractional stem-cell division inhibition and direct cytotoxic kill rate in tissue `u` | `[0, 1]`, `>= 0` (1/time) |
| `E_s_target(s)` | Expected number of `s_target` cells produced by one cell starting in `s` | `[0, 2]` |
| `EC50_crs`, `EC50_org_q`, `EC50_q` | Half-maximal concentrations for CRS severity, organ `org` injury, and substance `q` | concentration `> 0` |
| `ECMamt_i(t)`, `ECMspecVol_i` | Dry ECM mass in box `i`, and hydrated physical volume per unit dry ECM | mass `>= 0`, vol / mass |
| `ECMdegCoeff_i(t)`, `ECMsynth_i(t)`, `ecmProd_s` | Effective ECM degradation rate, total synthesis rate, and per-cell synthesis rate | 1/time, mass/time, mass/(cell*time) |
| `Efflux_CAR_i(t)`, `Efflux_T_i(t)` | Exit fluxes of local active CAR-T and endogenous T cells back to blood | cells / time `>= 0` |
| `Emax_in_u,q`, `Emax_in_int_u,q,r` | Single-drug and 2-way synergy stem-cell inhibition weights in Friberg tissue `u` | `[0, 1]`, real |
| `Emax_kl_u,q`, `Emax_kl_int_u,q,r` | Single-drug and 2-way synergy direct stem-cell kill rates in Friberg tissue `u` | `>= 0`, real |
| `Eng_CAR_tot(t)` | Global macrophage-amplified CAR-T target engagement signal | `>= 0` (cells) |
| `eps_T`, `eps_u` | Scale-invariant cell-density floor (cells/vol) and Friberg mature-count floor | `> 0` |
| `eta_CAR_inf`, `eta_T` | Maximum fold-increase in CAR-T and T-cell recruitment from `h_lysis` | `>= 0` |
| `eta_CTLA4_loc`, `eta_PD1`, `eta_PD1_CAR` | Local checkpoint blockade efficiencies on endogenous T cells and CAR-T cells | `[0, 1]` |
| `eta_dex_CAR`, `eta_dex_crs`, `eta_dex_irAE`, `eta_dex_T` | Steroid (`dex`) suppression of CAR-T, CRS, irAEs, and endogenous T cells | `[0, 1]` |
| `eta_Mac`, `eta_Mac_lys` | Maximum fold-increases in macrophage recruitment from `phi_dead_i` and `h_lysis` | `>= 0` |
| `eta_toci` | Maximum IL-6R blockade efficiency of tocilizumab against CRS | `[0, 1]` |
| `f_bar_i(t)` | Solid-tumor physical barrier factor (ECM and pressure) on CAR-T entry | `(0, 1]` |
| `f_int_i` | Fraction of box `i` physically excised (surgery) or killed (ablation) at `t_int` | `[0, 1]` |
| `f_niche(t)` | Shared systemic lymphoid homeostatic niche factor for T and CAR-T expansion | `[0, 1]` |
| `f_water_div` | Water fraction of newly created divided cell volume drawn from free fluid | `(0, 1]` |
| `F_mig_i_to_j,s(t)`, `F_mig_out_i,s(t)` | Integer count of state `s` cells moving from `i` to `j`, and total leaving `i` | integer `>= 0` |
| `frac_loc(r -> q, h_O2)`, `frac_met(r -> q)` | Local tumor prodrug conversion fraction and systemic parent-to-metabolite fraction | `[0, 1]` |
| `G_i(t)` | Complete spatial agent state tuple of grid box `i` at time `t` | tuple |
| `g_CTLA4`, `g_IL2_c`, `g_IL2_CAR` | Systemic anti-CTLA-4, systemic IL-2, and local CAR-T IL-2 proliferation boosts | `>= 0` |
| `g_hyp_acid_s` | Hypoxic glycolysis (Pasteur effect) acid amplification factor for state `s` | `>= 0` |
| `g_rec_IL2`, `g_rec_IL2_CAR`, `g_rec_PD1`, `g_rec_PD1_CAR` | IL-2 and anti-PD-1 fold-boosts to T-cell and CAR-T exhaustion recovery | `>= 0` |
| `gamma_debris(s, mode)` | Fraction of pre-death cell volume retained as solid debris on death via `mode` | `(0, 1]` |
| `gamma_p`, `gamma_u` | Solid pressure steepness exponent and Friberg bone-marrow rebound exponent | `>= 1`, `> 0` |
| `grad_u_i` | Estimated 3D spatial gradient of field `u` at box center `x_box_i` | vector in `R^3` |
| `h_add_q(t, i)` | Non-negative additive substance drive (0 at healthy drug-free baseline) | `[0, 1]` |
| `h_CAR(t, i)`, `h_imm(t, i)` | Ratio-dependent Hill killing responses for CAR-T cells and endogenous T cells | `[0, 1]` |
| `h_CRS_eff(t)` | Effective CRS severity Hill signal after tocilizumab blockade | `[0, 1]` |
| `h_org_q(t)`, `h_q(t, i)`, `h_ref_q`, `h_u,q` | Organ-specific, box-local, healthy-baseline, and Friberg-tissue Hill responses | `[0, 1]` |
| `haz0(s, e1)` | Baseline natural hazard rate of `(s, e1)` under healthy drug-free conditions | `>= 0` (1 / time) |
| `haz1_chem_i`, `haz1_i`, `haz_cyc_sub_i` | Chemical-only, effective Stage 1, and cycle-branch sub-hazard rates | `>= 0` (1 / time) |
| `haz_death_CAR_i`, `haz_death_Tcell_i` | Additive Stage 1 death hazards from CAR-T and endogenous T-cell killing | `>= 0` (1 / time) |
| `HazTot_i(s, t)` | Total Stage 1 exit hazard rate from live state `s` in box `i` | `>= 0` (1 / time) |
| `Het_i(t)`, `Het_split` | Local maximum heterogeneity score of box `i`, and 1-to-8 split threshold | `[0, 1]`, `(0, 1)` |
| `hill_crs`, `hill_org_q`, `hill_q` | Hill steepness exponents for CRS, organ injury, and substance `q` | `> 0` |
| `i, j` | Active 3D spatial grid box indices | positive integers |
| `Img_i` | Vector of baseline MRI/CT imaging covariates (perfusion, density) in box `i` | real vector |
| `In_i,s(t2)`, `Out_i,s(t2)` | Counts of cells transitioning into or out of live state `s` (excluding births/deaths) | integer `>= 0` |
| `Ind_i(s, c_idx)` | One-hot transition indicator vector for individual cell `c_idx` in state `s` | binary vector |
| `Influx_CAR_i(t)`, `Influx_T_i(t)` | Blood-to-box extravasation fluxes of CAR-T and endogenous T cells | cells / time `>= 0` |
| `J_CAR_A_i_to_j`, `J_CAR_X_i_to_j`, `J_TA_i_to_j`, `J_TX_i_to_j` | Directed face fluxes of active/exhausted CAR-T and T cells from `i` to `j` | cells / time `>= 0` |
| `J_rad_i,s,jump_r`, `jump_r`, `jump_max` | Cell count jumping `jump_r` DNA-damage levels at `t_rad`, jump size, max headroom | integers `>= 0` |
| `k_act_r(i)`, `k_auto_i`, `k_bind_q(comp)` | Local prodrug activation, passive debris autolysis, and cellular binding rates | `>= 0` (1 / time) |
| `k_circ_u`, `k_tr_u` | Friberg mature cell clearance rate and stem-cell maturation transit rate | `> 0` (1 / time) |
| `k_clear_CRS`, `k_clear_i(t)`, `k_phag_i(t)` | Blood CRS clearance, total debris clearance, and phagocytic clearance rates | `>= 0` (1 / time) |
| `k_decay_q`, `k_deg_0`, `k_deg_max` | Natural substance decay rate, baseline ECM turnover, and max MMP degradation rate | `>= 0` (1 / time) |
| `k_diff_q(comp1, comp2)` | First-order diffusive PK transfer rate constant from `comp1` to `comp2` | `>= 0` (1 / time) |
| `k_vasc_q(i)` | Direct capillary blood-to-box exchange rate constant for substance `q` in box `i` | `>= 0` (1 / time) |
| `N_CAR_target_all_i(t)` | Total cancer plus CAR-target-expressing healthy cells in box `i` (denominator of `r_CAR_i`) | integer `>= 0` |
| `k_eff_CAR_i`, `k_eff_i`, `k_inf_CAR_i`, `k_inf_i` | Local CAR-T and T-cell tissue exit rates (1/time) and blood entry rates (1/(time*vol)) | `>= 0` |
| `k_elim_q(t)`, `k_elim_q0`, `k_elim_q_min` | Effective, healthy-baseline, and positive floor central elimination rates of `q` | `> 0` (1 / time) |
| `k_rep_org`, `k_to_mem` | Slow organ natural repair rate and effector-to-memory CAR-T differentiation rate | `>= 0` (1 / time) |
| `K_ag`, `K_apc`, `K_bbb_org`, `K_eng`, `K_exh_CAR` | Half-max constants for antigen priming, APC boost, BBB injury, CAR engagement, exhaustion | `> 0` |
| `K_fluid`, `K_solid` | Effective bulk interstitial fluid stiffness and solid tissue stiffness | pressure `> 0` |
| `K_mac_crs`, `K_off_org`, `K_prolif_CAR`, `K_react`, `K_vol_s,q` | Half-max constants for macrophage CRS, off-tumor injury, CAR proliferation, reactivation, swelling | `> 0` |
| `K_part_q(i)` | Tissue-to-plasma partition coefficient of substance `q` in box `i` | `> 0` |
| `kap_crs_org`, `kap_irAE_org`, `kap_off_org`, `kap_org_q`, `kap_org_int_q,r`, `kap_rad_org` | Organ `org` injury rate coefficients for CRS, irAE, CAR-T off-tumor, chemo, 2-way chemo, radiation | `>= 0` (or real for `int`) |
| `kappa_fl_0`, `kappa_fl_i(t)`, `kappa_fl_ij(t)` | Base, local, and harmonic-mean face hydraulic fluid permeabilities | len^2 / (pres*time) `> 0` |
| `L_lymph_i`, `L_vasc_i` | Lymphatic drainage and vascular hydraulic filtration conductances per unit volume | `>= 0` (1 / (pres*time)) |
| `L_niche_max`, `L_total_c(t)` | Shared systemic lymphoid carrying capacity and total circulating T + CAR-T pool | cells `> 0`, `>= 0` |
| `lam_dna1(s)`, `lam_dna2(s)` | Single-track and two-track sub-lethal DNA-break rates from radiation | `>= 0` (1/Gy, 1/Gy^2) |
| `lineage` | Resident non-cancer healthy cell lineage label | element of `Set_lineages` |
| `m` | Child sub-box index (`1..8`) during 1-to-8 split or 8-to-1 merge | `1, 2, ..., 8` |
| `m_crowd(s)`, `m_crowd_imm`, `m_mig`, `m_tr_u` | Crowding exponents (state `s`, immune, crawling) and number of Friberg transit stages | `> 0`, integer `>= 1` |
| `Mac_i(t)` | Continuous active macrophage count inside box `i` | cells `>= 0` |
| `mat`, `max_DNA`, `max_mat`, `max_phys` | Cellular maturity level, and maximum discrete levels of DNA damage, maturity, physical damage | integers `>= 0` |
| `MetabIn_q(t)` | Systemic metabolic production rate of active/toxic metabolite `q` in blood `c` | amount / time `>= 0` |
| `mitosisWaterRate_i(t)` | Rate of free interstitial water drawn by newly divided cells in box `i` | volume / time `>= 0` |
| `mode` | Cell death pathway label (`apoptosis`, `necrosis`, `ablation_necrosis`, `rad_death`, `immune_lysis`) | discrete label |
| `mu_adv_s`, `mu_CAR_adv` | Solid-pressure mechanical pushing mobilities of state `s` and CAR-T cells | len^2 / (pres*time) `>= 0` |
| `mu_ag_exh`, `mu_exh_0`, `mu_exh_CAR_i`, `mu_exh_i`, `mu_pdl1_CAR`, `mu_tonic_CAR`, `mu_tumor_exh` | Antigen, base, total CAR-T, total T-cell, PD-L1, tonic, and tumor-driven exhaustion rates | `>= 0` (1 / time) |
| `mu_dna_i,s` | Expected sub-lethal `dmg_DNA` jump intensity at `t_rad` | `>= 0` |
| `mu_rec_0`, `mu_rec_CAR0`, `mu_rec_CAR_i`, `mu_rec_i` | Base and effective exhaustion recovery rates for endogenous T cells and CAR-T cells | `>= 0` (1 / time) |
| `n_biop`, `n_sub` | Total number of initial biopsies, and number of mechanical/fluid sub-steps per `dt` | positive integers |
| `N_b,s`, `N_biop_all`, `N_biop_cancer` | Biopsy cell counts (per state `s`, all live cells, all cancer cells) | integers `>= 0` |
| `N_cancer_i(t)`, `N_healthy_i(t)`, `N_tot_i(t)` | Integer live cancer, resident healthy, and total live cell counts in box `i` | integers `>= 0` |
| `N_CAR_pos_i(t)` | Local CAR-target-weighted cancer cell count in box `i` | `>= 0` |
| `N_est_all_global`, `N_est_all_grid`, `N_est_cancer_global`, `N_est_cancer_grid` | Global-scaling vs. grid-summed initial estimates of total and cancer cells | `>= 0` |
| `N_i,clone(t)`, `N_i,s(t)`, `N_i,s_local(t2)`, `N_i,s_surv`, `N_vec_i(t)` | Per-clone, per-state, post-Markov, post-radiation-survival counts, and full count vector | integers `>= 0` |
| `Nbr_i(t)` | Set of active leaf grid boxes sharing a face with box `i` | subset of `Set_grid_active(t)` |
| `netFluidEx_i(t)` | Conservative net interstitial fluid volume exchange rate into box `i` | volume / time |
| `OER_factor_i`, `OER_max` | Local oxygen enhancement factor `(0, 1]` and maximum OER ratio (typically `2.5` to `3.0`) | `(0, 1]`, `> 1` |
| `Omega_i`, `omega_ref_q` | Fixed 3D cuboidal boundary of box `i`, and AMR refinement weight for substance `q` | 3D box, `[0, 1]` |
| `org` | Slow or non-dividing healthy organ index (`heart, kidney, liver, nerves, lung, gut, neuro`) | organ label |
| `P` | Parent box index formed by an 8-to-1 octree merge | grid index |
| `P_0`, `P_cap_eff`, `P_fluid_i(t)`, `P_lymph`, `P_solid_i(t)` | Baseline fluid, effective capillary, local fluid, lymphatic threshold, and local solid pressures | pressure |
| `p_acid_s`, `p_mmp_Mac`, `p_mmp_s` | Baseline per-cell aerobic acid secretion and MMP secretion rates | amount / (cell*time) `>= 0` |
| `p_body` | Non-tumor peripheral body PK compartment | compartment label |
| `p_car`, `p_imm` | Hill steepness exponents for CAR-T and endogenous T-cell ratio killing | `> 0` |
| `p_evade(clone)` | Immune-evasion / checkpoint expression strength of cancer clone | `[0, 1]` |
| `p_init_i,s` | Interpolated initial fraction of live cells in state `s` inside box `i` at `t = 0` | `[0, 1]` |
| `p_jump_i,s(jump_r)`, `p_lethal_i,s` | Truncated-Poisson DNA jump probability and LQ prompt lethal kill probability at `t_rad` | `[0, 1]` |
| `p_mig_i,s(t)`, `p_mig_ij,s(t)` | Out-migration exit probability and conditional neighbor choice probability | `[0, 1]` |
| `Perfusion_scan(x)` | Blood perfusion intensity at 3D point `x` from baseline MRI/CT scan | `>= 0` |
| `phase` | Discrete cell-cycle phase (`G0`, `G1`, `S`, `G2M`, `sen`) | discrete label |
| `phi_0`, `phi_max_i`, `phi_solid_i(t)` | Stress-free threshold, max solid packing ceiling, and current solid volume fraction | `[0, 1]` or `>= 0` |
| `phi_crowd_i(s, t)`, `phi_crowd_imm_i(t)` | Mechanical contact-inhibition crowding factors for state `s` and immune proliferation | `[0, 1]` |
| `phi_dead_i(t)`, `phi_ecm_i(t)`, `phi_ecm_ij(t)` | Local dead-debris fraction, local ECM fraction, and face-average ECM fraction | `>= 0` |
| `phi_evade_i(t)` | Tumor-weighted local immune-evasion level in box `i` | `[0, 1]` |
| `phi_m50`, `phi_rec_Mac` | Half-saturation debris fractions for macrophage phagocytosis and recruitment | `> 0` |
| `Prob1_i`, `Prob2_i`, `Prob3_i` | Stage 1, Stage 2, and Stage 3 conditional Markov transition probabilities | `[0, 1]` |
| `Prod_q(t, i)` | Local production/release rate of Category 3 substance `q` in box `i` | amount / time `>= 0` |
| `Prolif_CAR_i(t)`, `Prolif_T_i(t)` | Local proliferation rates of active CAR-T and endogenous T cells in box `i` | cells / time `>= 0` |
| `psi_kidney_q`, `psi_liver_q` | Renal and hepatic elimination sensitivity fractions for dynamic substance `q` | `[0, 1]` |
| `psi_lim_i` | Scalar slope limiter for monotone sub-grid reconstruction during 1-to-8 split | `[0, 1]` |
| `q, r` | Modeled substance indices (`q, r in Set_sub`) | substance labels |
| `Q_fl_i_to_j`, `Q_raw_i_to_j`, `Q_out_raw_i` | Limited and raw directed Darcy fluid fluxes, and total raw fluid outflow | volume / time `>= 0` |
| `Q_inj_i(t)` | External physical liquid volume injection rate into box `i` (drug or CAR-T carrier) | volume / time `>= 0` |
| `Q_lymph_eff_i`, `Q_lymph_i(t)` | Limited and raw one-way lymphatic fluid drainage rates from box `i` | volume / time `>= 0` |
| `Q_vasc_eff_i`, `Q_vasc_i(t)`, `Q_vasc_in_i`, `Q_vasc_out_i` | Limited, raw net, raw inflow, and raw outflow transvascular fluid rates | volume / time |
| `r50_car`, `r50_imm`, `r_CAR_i(t)`, `r_imm_i(t)` | Half-max and current effector-to-target ratios for CAR-T and endogenous T cells | `> 0`, `>= 0` |
| `r_crawl_ij,s`, `r_mig_ij,s`, `r_push_ij,s`, `R_mig_i,s` | Crawling, total, pushing, and summed out-migration rates from box `i` | `>= 0` (1 / time) |
| `r_homeo_CAR`, `r_homeo_mem`, `r_react` | Homeostatic CAR-T/memory expansion rates and memory reactivation rate | `>= 0` (1 / time) |
| `R_CAR`, `R_CAR_inj`, `R_CAR_loc`, `R_CAR_sys` | Total, per-box local, total local, and systemic IV CAR-T delivery rates | cells / time `>= 0` |
| `R_q`, `R_q_inj`, `R_q_loc`, `R_q_sys`, `R_vol_inj` | Total, per-box, total local, systemic substance rates (amt/time), and liquid rate (vol/time) | `>= 0` |
| `rate2_i`, `rate3_i` | Decoupled positive Stage 2 and Stage 3 instantaneous transition rates | `>= 0` |
| `rew(s -> s_next, s_target)` | Number of live `s_target` cells produced by transition `s -> s_next` | `{0, 1, 2}` |
| `rf_CAR`, `rf_q`, `rf_vasc_q` | Convective fluid drag/sieving factors for CAR-T cells, tissue solutes, and vessels | `[0, 1]` |
| `rho_CAR_loc`, `rho_prime_0`, `rho_prime_eff`, `rho_T_loc` | Local CAR-T, base/effective systemic T-cell, and local IL-2 T-cell expansion rates | `>= 0` (1 / time) |
| `s, s_next` | Discrete cell state indices (`s in Set_live`, `s_next in Set_total`) | discrete states |
| `s_E`, `s_Mac_i` | Baseline systemic T-cell production (cells/time) and macrophage influx (cells/(vol*time)) | `>= 0` |
| `s_rad(s)` | Intrinsic radiosensitivity multiplier of cell state `s` | `> 0` |
| `Set_cancer`, `Set_healthy`, `Set_live`, `Set_sen` | Live cancer, live resident healthy, combined live, and senescent state sets | finite sets |
| `Set_clones`, `Set_lineages`, `Set_death`, `Set_single`, `Set_tuple`, `Set_total` | Clone labels, healthy lineages, death outcomes, single states, daughter tuples, full target space | finite sets |
| `Set_comp`, `Set_Nc`, `Set_Np`, `Set_Sc`, `Set_Sp` | All PK compartments, well/poorly perfused box sets, combined central/peripheral sets | finite sets |
| `Set_grid_active(t)`, `Set_grid_tumor`, `Set_int`, `Set_loc_q` | Active leaf boxes, initial tumor boxes, intervention boxes, local-ODE injection boxes | finite sets |
| `Set_sub`, `Set_sub_dyn`, `Set_sub_endo`, `Set_sub_homeo` | All substances, and Category 1 (dynamic), Category 3 (endogenous), Category 2 (homeostatic) sets | finite sets |
| `sigma_CRS`, `sigma_CRS_IL2`, `sigma_CRS_off` | Systemic CRS cytokine release rates from tumor engagement, IL-2, and off-tumor CAR-T | conc / (cell*time) `>= 0` |
| `sigma_lysis(mode)`, `sigma_sasp_s` | Lysis/DAMP release per dead volume and SASP secretion rate per senescent cell | `>= 0` |
| `Stem_u(t)`, `Tr_u,idx(t)` | Friberg proliferating stem-cell pool and maturation transit compartment `idx` | count or conc `>= 0` |
| `Suit_ij,s(t)` | Dimensionless neighbor crawling suitability/resistance factor from `i` to `j` | `>= 0` |
| `Surv_i(s, t1, t)` | Survival probability that no Stage 1 event happens to state `s` in `[t1, t]` | `(0, 1]` |
| `t`, `T`, `t_int`, `t_rad` | Current simulation time, total horizon, surgery/ablation time, radiation fraction time | time `>= 0` |
| `T_nbr_flux_iA(t)`, `T_nbr_flux_iX(t)` | Net conservative neighbor fluxes of active and exhausted T cells into box `i` | cells / time |
| `targetCellSize_i,s(t)`, `tau_vol_s` | Target individual cell volume and exponential volume-response lag time | volume `> 0`, time `> 0` |
| `tau_mig_i,s(t)` | Integrated out-migration hazard of state `s` over `[t, t + dt]` | `>= 0` |
| `tol_loc_q` | Concentration tolerance for a well-perfused box to exit `Set_loc_q` | concentration `> 0` |
| `Trans_i(s, s_next)` | Full one-step Markov transition probability from `s` to `s_next` in box `i` | `[0, 1]` |
| `TrueDeath_ablate_i,s`, `TrueDeath_i,s(t2, mode)`, `TrueDeath_rad_i,s` | True cell death counts from ablation, Markov step (excluding dividing parents), and radiation | integers `>= 0` |
| `u`, `u_floor` | Fast-renewing Friberg tissue label (or dummy integration/field variable), and AMR floor | label, `>= 0` |
| `V_cell_b`, `V_cell_biop`, `V_cell_i0`, `V_cell_tumor` | Usable cellular volumes (biopsy `b`, all biopsies, box `i` at `t=0`, whole tumor at `t=0`) | volume `>= 0` |
| `V_drain_max_i` | Maximum free fluid volume safely drainable from box `i` above `VolFluid_min_i` | volume `>= 0` |
| `V_geom_i`, `V_max_box`, `V_min_box`, `V_phys_i(t)` | Fixed box volume, merge ceiling, split floor, and actual physical tissue volume | volume `> 0` (or `>= 0`) |
| `VolCell_i`, `VolDead_b`, `VolDead_i`, `VolDead_inflow_i`, `VolECM_b`, `VolECM_i`, `VolFluid_i`, `VolFluid_min_i`, `VolOther_i` | Physical volumes of cells, dead debris, ECM, free fluid (and floor), and other space | volume `>= 0` |
| `w_CAR_i`, `w_inj_q,i` | Spatial depot weights for intratumoral CAR-T and drug injection | `[0, 1]`, sum to 1 |
| `w_comp`, `w_conc`, `w_dens` | Weights combining composition, concentration, and density in `Dissim_ij` | `[0, 1]`, sum to 1 |
| `w_imm(mode)` | Immunogenicity weight of death pathway `mode` for systemic T-cell priming | `>= 0` |
| `w_split_m(u)` | Conservative child split weight (`m = 1..8`) reconstructed for field `u` | `[0, 1]`, sum to 1 |
| `W_marrow(t)`, `W_marrow0`, `W_u(t)`, `W_u0`, `W_u_crit` | Bone-marrow proxy and Friberg mature functional cell count, baseline, and safety floor | `>= 0`, `> 0` |
| `weight2_i`, `weight3_i` | Normalized instantaneous Stage 2 and Stage 3 outcome weights | `[0, 1]` |
| `x`, `x_box_i`, `x_center`, `x_coord_b` | 3D position vector, box `i` center, tumor reference center, biopsy `b` coordinate | 3D point in `R^3` |

---

## Short Glossary of Biology Words

- **Ablation:** Destroying tumor tissue in place using extreme cold (cryoablation), heat (radiofrequency or microwave ablation), or focused ultrasound (HIFU), without cutting it out of the body.
- **Acidosis:** Acid buildup (low pH) in tissue, caused when poorly oxygenated tumor cells switch to fast sugar fermentation (glycolysis) and pump out lactic acid.
- **Angiogenesis:** The growth of new blood vessels into a tumor.
- **Antigen:** A protein marker on or inside a cell that immune cells can recognize as a target.
- **Antigen escape:** When cancer cells mutate and stop showing the target antigen (such as `alpha_CAR = 0`), allowing them to survive immune or CAR-T attack.
- **Apoptosis:** Neat, programmed cell suicide where a cell shrinks and packages its remains cleanly, causing little inflammation.
- **Biopsy:** A small physical sample of tissue removed with a needle for laboratory testing.
- **CAR-T cell:** A patient's own T cell genetically engineered in a lab to recognize a chosen cancer surface marker and kill matching tumor cells.
- **Cell cycle:** The ordered steps a cell follows to grow and divide (`G0` resting, `G1` growth, `S` DNA copying, `G2M` preparation and splitting).
- **Checkpoint inhibitor:** An immunotherapy drug (like anti-PD-1 or anti-CTLA-4) that blocks tumor "stop" signals so T cells stay active.
- **Clone:** A group of cancer cells that share the same set of genetic mutations.
- **Cytokine:** A signaling protein released by cells to coordinate immune responses and inflammation (for example, IL-2 or IL-6).
- **Cytokine Release Syndrome (CRS):** A dangerous body-wide inflammatory storm caused when many activated CAR-T cells and macrophages flood the blood with cytokines.
- **DAMPs:** Damage-Associated Molecular Patterns: alarm molecules spilled out when a cell ruptures (necrosis), alerting and recruiting immune cells.
- **Dedifferentiation:** When a more mature cancer cell slides backward into an immature, stem-like state under stress.
- **Epitope spreading:** When killing tumor cells (for example with CAR-T or radiation) spills secondary tumor antigens that wake up natural T cells to attack other clones, even clones lacking the original CAR target.
- **Exhaustion (T cell):** A tired, dysfunctional state where T cells stop killing effectively after prolonged exposure to tumor checkpoints, low oxygen, or acid.
- **Extracellular matrix (ECM):** The wet structural protein web (such as collagen) surrounding cells inside solid tissue.
- **Fractionation (radiotherapy):** Splitting a total radiation dose into many small daily treatments so healthy tissue can repair DNA damage between sessions.
- **Hypoxia:** Low oxygen levels in tissue, common in poorly perfused tumor interiors.
- **ICANS:** Immune Effector Cell-Associated Neurotoxicity Syndrome: brain and nervous system side effects triggered by severe CRS and CAR-T cells crossing a disrupted blood-brain barrier.
- **Immunoediting:** Natural selection of tumor clones by the immune system, where visible clones get killed and hidden clones survive and take over.
- **Interstitial fluid:** Free water filling the tiny gaps between cells and ECM fibers.
- **irAE:** Immune-Related Adverse Event: autoimmune inflammation of healthy organs (such as colon, lungs, liver, or heart) caused by checkpoint inhibitor drugs.
- **Lymphatic vessels:** Tiny drainage channels that carry excess interstitial fluid out of healthy tissue; often crushed or missing inside solid tumor cores.
- **Lymphodepletion:** Giving chemotherapy before CAR-T infusion to clear out existing immune cells, freeing up homeostatic growth signals so infused CAR-T cells expand strongly.
- **Macrophage:** An innate cleanup immune cell that eats dead cell debris (phagocytosis) and presents tumor antigens to prime T cells.
- **Metabolite:** A chemical byproduct formed when the body or tumor cells break down a drug (or when cells process nutrients).
- **Mitosis / Mitotic catastrophe:** Mitosis is cell division into two daughters. Mitotic catastrophe is failed division caused by heavy DNA damage, leading to cell death.
- **MMP (Matrix Metalloproteinase):** Enzymes secreted by invasive tumor cells, fibroblasts, and macrophages that chew through the ECM scaffold.
- **Mutation:** A permanent change in a cell's DNA sequence.
- **Myelosuppression:** Temporary drop in bone-marrow blood cell production (especially white blood cells / neutrophils) after chemotherapy.
- **Necrosis / Necrotic core:** Messy cell death where a cell swells and bursts open, spilling toxic contents; a dead interior region of a tumor is a necrotic core.
- **OER (Oxygen Enhancement Ratio):** The factor (typically 2.5 to 3) by which well-oxygenated cells are more sensitive to radiation than oxygen-starved cells.
- **Perfusion:** Blood flow delivering oxygen, nutrients, and drugs through tissue.
- **Pharmacodynamics (PD):** What a drug does to cells and organs as a function of concentration.
- **Pharmacokinetics (PK):** What the body does to a drug (absorption, distribution, metabolism, and elimination).
- **Plasticity:** Reversible switching of a cell's behavior or maturity state without a permanent DNA mutation.
- **Prodrug:** An inactive or weak drug that must be chemically converted (in the liver or inside hypoxic tumor cells) into its active cancer-killing form.
- **Quiescence (`G0`):** A reversible resting state outside the active cell-division cycle.
- **SASP:** Senescence-Associated Secretory Phenotype: inflammatory signals continuously secreted by senescent cells.
- **Senescence:** Permanent exit from the cell cycle (`phase = sen`) where a damaged cell stops dividing forever without immediately dying.
- **Stem-like cell:** An immature cell (`mat = 0`) capable of self-renewal and often more resistant to chemotherapy and radiation.
- **Stroma:** Supporting non-cancer tissue around tumor cells (fibroblasts, blood vessels, ECM).
- **T cell:** An adaptive immune hunter cell that recognizes specific tumor antigens and kills matching cancer cells.
- **Tocilizumab:** An anti-IL-6-receptor antibody rescue drug used to calm severe CRS without stopping CAR-T tumor killing.
- **Warburg / Pasteur effect:** Tumor cells' tendency to produce lactic acid even with oxygen present (Warburg), and to ramp up acid production even further when oxygen is low (Pasteur).

---